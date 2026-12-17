"""Unit tests for bin/fold/run_chai1.py's input preparation (no chai-lab / GPU needed)."""

import gzip
import json
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parents[2] / "bin" / "fold"
sys.path.insert(0, str(BIN))

import run_chai1 as rc  # noqa: E402


def write(tmp_path: Path, name: str, text: str) -> Path:
    p = tmp_path / name
    p.write_text(text)
    return p


def test_msa_rows_key_on_taxid_and_label_sources():
    rows = rc.msa_rows(
        ">query\nPEPTIDE\n"
        ">UniRef100_A0A123 n=1 Tax=Homo sapiens TaxID=9606 RepID=A0A123_HUMAN\nPEPTIDA\n"
        ">tr|Q12345|Q12345_MOUSE desc OS=Mus musculus OX=10090\nPEPTIDQ\n"
        ">MGYP000123\nPEPTIDK\n"
    )
    assert [r["source_database"] for r in rows] == ["query", "uniref90", "bfd_uniclust", "bfd_uniclust"]
    assert [r["pairing_key"] for r in rows] == ["", "9606", "10090", ""]


def test_prepare_inputs_writes_one_msa_per_unique_sequence(tmp_path):
    fasta = write(tmp_path, "q.fasta", ">a\nPEPTIDE\n>b\nPEPTIDE\n>c\nMKV\n")
    a = write(tmp_path, "a.a3m", ">q\nPEPTIDE\n>hit TaxID=9606\nPEPTIDA\n")
    c = write(tmp_path, "c.a3m", ">q\nMKV\n")
    out = rc.prepare_inputs(fasta, tmp_path / "w", [a, a, c])
    assert out["fasta"].read_text() == (
        ">protein|name=A\nPEPTIDE\n>protein|name=B\nPEPTIDE\n>protein|name=C\nMKV\n"
    )
    assert set(out["msas"]) == {rc.pqt_basename("PEPTIDE"), rc.pqt_basename("MKV")}
    assert out["m8"] is None


def test_template_rows_stage_gzipped_cifs(tmp_path):
    tdir = tmp_path / "templates"
    tdir.mkdir()
    (tdir / "tmpl001.cif").write_text("data_tmpl001\n")
    seq = "PEPTIDE"
    import hashlib

    index = {hashlib.md5(seq.encode()).hexdigest(): [{
        "cif": "tmpl001.cif", "template_chain": "A", "identity": 0.9,
        "query_indices": [1, 2, 3], "template_indices": [0, 1, 2],
    }]}
    (tdir / "index.json").write_text(json.dumps(index))
    fasta = write(tmp_path, "q.fasta", ">a\nPEPTIDE\n>b\nMKV\n")
    out = rc.prepare_inputs(fasta, tmp_path / "w", None, tdir, ["A"])
    (row,) = [line.split("\t") for line in out["m8"].read_text().splitlines()]
    assert row[:2] == ["A", "tmpl001_A"]
    assert row[6:10] == ["2", "4", "1", "3"]
    with gzip.open(out["cif_folder"] / "TMPL001.cif.gz", "rt") as f:
        assert f.read() == "data_tmpl001\n"


def test_chai_fasta_records_reads_entity_types_in_order():
    text = (
        ">protein|name=A\nPEPTIDE\n"
        ">glycan|name=B\nNAG(4-1 NAG)\n"
        ">ligand|name=C\nCCO\n"
    )
    assert rc.chai_fasta_records(text) == [
        ("protein", "PEPTIDE"),
        ("glycan", "NAG(4-1 NAG)"),
        ("ligand", "CCO"),
    ]


def test_msa_lookup_sequence_encodes_modifications_as_x():
    """Chai-1 hashes AllAtomEntityData.sequence, which is X at a modified residue."""
    assert rc.msa_lookup_sequence("AC(SEP)EF") == "ACXEF"
    assert rc.msa_lookup_sequence("PEPTIDE") == "PEPTIDE"


def test_prepare_inputs_uses_a_prebuilt_entity_fasta(tmp_path):
    fasta = write(tmp_path, "in.fasta", ">a\nPEPTIDE\n")
    chai_fasta = write(
        tmp_path, "chai.fasta", ">protein|name=A\nPEPTIDE\n>glycan|name=B\nNAG\n"
    )
    out = rc.prepare_inputs(fasta, tmp_path / "work", chai_fasta=chai_fasta)
    assert out["n_chains"] == 2
    assert Path(out["fasta"]).read_text() == chai_fasta.read_text()


def test_prepare_inputs_rejects_a_mismatched_entity_fasta(tmp_path):
    fasta = write(tmp_path, "in.fasta", ">a\nPEPTIDE\n>b\nMKTAYIA\n")
    chai_fasta = write(tmp_path, "chai.fasta", ">protein|name=A\nPEPTIDE\n")
    try:
        rc.prepare_inputs(fasta, tmp_path / "work", chai_fasta=chai_fasta)
    except ValueError as exc:
        assert "must agree in number and order" in str(exc)
    else:
        raise AssertionError("expected a ValueError")


def test_prepare_inputs_keys_the_msa_on_the_modified_sequence(tmp_path):
    """A record carrying (CCD) must still find its MSA, under the X-encoded hash."""
    fasta = write(tmp_path, "in.fasta", ">a\nPEPTIDE\n")
    a3m = write(tmp_path, "a.a3m", ">query\nPEPTIDE\n>hit\nPEPTIDA\n")
    chai_fasta = write(tmp_path, "chai.fasta", ">protein|name=A\nPEPT(SEP)DE\n")
    out = rc.prepare_inputs(fasta, tmp_path / "work", a3m_paths=[a3m], chai_fasta=chai_fasta)
    assert list(out["msas"]) == [rc.pqt_basename("PEPTXDE")]


def _modelcif_with_ligand(tmp_path: Path) -> str:
    """A tiny mmCIF written the way chai_lab writes its own: modelcif + ihm.

    cif_utils._to_chem_component names a ligand residue LIG<asym_id>, so this is
    the shape rename_ligand_residues has to cope with.
    """
    import modelcif
    import modelcif.dumper
    import modelcif.model
    from ihm import LPeptideChemComp, NonPolymerChemComp

    lig = modelcif.AsymUnit(modelcif.Entity([NonPolymerChemComp(id="LIG2")], description="ligand"), id="B")
    pro = modelcif.AsymUnit(
        modelcif.Entity([LPeptideChemComp("ALA", "A", code_canonical="A")], description="prot"), id="A"
    )

    class _Model(modelcif.model.AbInitioModel):
        def get_atoms(self):
            yield modelcif.model.Atom(
                asym_unit=pro, seq_id=1, atom_id="CA", type_symbol="C", x=0.0, y=0.0, z=0.0
            )
            yield modelcif.model.Atom(
                asym_unit=lig, seq_id=1, atom_id="C1", type_symbol="C", x=1.0, y=1.0, z=1.0
            )

        def add_scores(self):
            pass

    system = modelcif.System(title="t")
    system.model_groups.append(
        modelcif.model.ModelGroup([_Model(assembly=modelcif.Assembly([pro, lig]), name="m")])
    )
    out = tmp_path / "model.cif"
    with open(out, "w") as fh:
        modelcif.dumper.write(fh, [system])
    return out.read_text()


def test_rename_ligand_residues_restores_the_ccd_code(tmp_path):
    pytest = __import__("pytest")
    pytest.importorskip("modelcif")
    pytest.importorskip("gemmi")
    text = _modelcif_with_ligand(tmp_path)
    assert "LIG2" in text

    renamed = rc.rename_ligand_residues(text, {"B": "V8P"})
    assert "LIG2" not in renamed
    assert "V8P" in renamed

    import gemmi

    block = gemmi.cif.read_string(renamed).sole_block()
    comps = {row[0] for row in block.find("_atom_site.", ["label_comp_id"])}
    assert comps == {"ALA", "V8P"}
    assert {row[0] for row in block.find("_chem_comp.", ["id"])} == {"ALA", "V8P"}


def test_rename_ligand_residues_leaves_other_chains_alone(tmp_path):
    pytest = __import__("pytest")
    pytest.importorskip("modelcif")
    pytest.importorskip("gemmi")
    text = _modelcif_with_ligand(tmp_path)
    renamed = rc.rename_ligand_residues(text, {"Z": "V8P"})
    assert "LIG2" in renamed and "V8P" not in renamed


def test_rename_ligand_residues_is_a_no_op_without_a_map():
    assert rc.rename_ligand_residues("data_x\n", {}) == "data_x\n"


def test_rename_ligand_residues_deduplicates_chem_comp_for_repeated_ccd():
    pytest = __import__("pytest")
    gemmi = pytest.importorskip("gemmi")
    cif = (
        "data_m\n"
        "loop_\n"
        "_chem_comp.id\n"
        "ALA\n"
        "LIG2\n"
        "LIG3\n"
        "loop_\n"
        "_atom_site.group_PDB\n"
        "_atom_site.id\n"
        "_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n"
        "_atom_site.label_comp_id\n"
        "_atom_site.label_asym_id\n"
        "_atom_site.auth_comp_id\n"
        "_atom_site.auth_asym_id\n"
        "_atom_site.Cartn_x\n"
        "_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n"
        "ATOM 1 C CA ALA A ALA A 0.0 0.0 0.0\n"
        "HETATM 2 C C1 LIG2 B LIG2 B 5.0 0.0 0.0\n"
        "HETATM 3 C C1 LIG3 C LIG3 C 10.0 0.0 0.0\n"
    )
    renamed = rc.rename_ligand_residues(cif, {"B": "ATP", "C": "ATP"})
    block = gemmi.cif.read_string(renamed).sole_block()
    chem_comps = [row[0] for row in block.find("_chem_comp.", ["id"])]
    assert chem_comps == ["ALA", "ATP"]
    atoms = [(row[0], row[1]) for row in block.find("_atom_site.", ["label_asym_id", "label_comp_id"])]
    assert atoms == [("A", "ALA"), ("B", "ATP"), ("C", "ATP")]
