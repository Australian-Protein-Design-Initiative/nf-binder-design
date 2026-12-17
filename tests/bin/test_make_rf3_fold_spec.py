#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = ["pytest"]
# ///

"""
Unit tests for bin/fold/make_rf3_fold_spec.py.

    uv run --with pytest pytest tests/bin/test_make_rf3_fold_spec.py -q
"""

import importlib.util
from pathlib import Path

import pytest

_MODPATH = Path(__file__).resolve().parents[2] / "bin" / "fold" / "make_rf3_fold_spec.py"
_spec = importlib.util.spec_from_file_location("make_rf3_fold_spec", _MODPATH)
mrfs = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mrfs)

TARGET = "AFTVTVPKDLYVVEY"
BINDER = "SEELRKKKFESTVLA"


def _write(p: Path, text: str) -> Path:
    p.write_text(text)
    return p


def test_chain_ordered_msas_accepted(tmp_path):
    fasta = _write(tmp_path / "pair.fasta", f">t\n{TARGET}\n>b\n{BINDER}\n")
    t = _write(tmp_path / "t.a3m", f">t TaxID=1\n{TARGET}\n")
    b = _write(tmp_path / "b.a3m", f">b TaxID=2\n{BINDER}\n")
    spec = mrfs.make_rf3_fold_spec(fasta, "x", a3m_paths=[t, b])
    assert [c["msa_path"] for c in spec["components"]] == [t.name, b.name]


def test_swapped_msas_rejected(tmp_path):
    # Bug class of commit 1ae37a8: a mis-ordered a3m bundle otherwise folds
    # each chain against another chain's MSA with no error from RF3.
    fasta = _write(tmp_path / "pair.fasta", f">t\n{TARGET}\n>b\n{BINDER}\n")
    t = _write(tmp_path / "t.a3m", f">t TaxID=1\n{TARGET}\n")
    b = _write(tmp_path / "b.a3m", f">b TaxID=2\n{BINDER}\n")
    with pytest.raises(ValueError, match="chain order"):
        mrfs.make_rf3_fold_spec(fasta, "x", a3m_paths=[b, t])


def test_poly_alanine_binder_declared_as_protein(tmp_path):
    # Without an explicit chain_type, atomworks infers it from the alphabet and folds a
    # poly-alanine binder as poly-adenosine RNA (RF3_SEQUENCE_TYPE_BUG.md).
    fasta = _write(tmp_path / "pair.fasta", f">t\n{TARGET}\n>b\nAAAAAAAAAA\n")
    spec = mrfs.make_rf3_fold_spec(fasta, "x")
    assert [c["chain_type"] for c in spec["components"]] == ["polypeptide(L)"] * 2


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-q"]))


def _pdl1_templates(tmp_path: Path, query: str) -> Path:
    mt_spec = importlib.util.spec_from_file_location("match_templates", _MODPATH.parent / "match_templates.py")
    mt = importlib.util.module_from_spec(mt_spec)
    mt_spec.loader.exec_module(mt)
    pdb = _MODPATH.parents[2] / "examples" / "fold-pulldown" / "input" / "PDL1.pdb"
    accepted, report = mt.match_templates([pdb], [("q", query)], 0.3, 0.3, 40, 4)
    out = tmp_path / "fold_templates"
    mt.write_outputs(accepted, report, out)
    return out


def _pdl1_seq() -> str:
    lines = (_MODPATH.parents[2] / "examples" / "fold-pulldown" / "input" / "targets.fasta").read_text().split(">")[1]
    return "".join(lines.splitlines()[1:])


def test_template_chain_becomes_inplace_structure(tmp_path):
    gemmi = pytest.importorskip("gemmi")
    pytest.importorskip("Bio")
    seq = _pdl1_seq()
    query = "GSHMA" + seq[:40] + "WWW" + seq[40:]
    fasta = _write(tmp_path / "pair.fasta", f">t\n{query}\n>b\n{BINDER}\n")
    t_a3m = _write(tmp_path / "t.a3m", f">q\n{query}\n")
    b_a3m = _write(tmp_path / "b.a3m", f">q\n{BINDER}\n")
    out = tmp_path / "out"
    out.mkdir()
    spec = mrfs.make_rf3_fold_spec(
        fasta, "x", [t_a3m, b_a3m], out_dir=out,
        templates_dir=_pdl1_templates(tmp_path, query), template_chains=["A"],
    )
    target, binder = spec["components"]
    assert target == {"path": f"{mrfs.TEMPLATE_DIR_NAME}/chain_A.cif", "custom_parse_kwargs": {"add_missing_atoms": True}}
    assert binder == {"seq": BINDER, "chain_id": "B", "chain_type": "polypeptide(L)", "msa_path": "b.a3m"}
    assert spec["template_selection"] == ["A"]
    assert spec["msa_paths"] == {"A": "t.a3m"}

    st = gemmi.read_structure(str(out / target["path"]))
    st.setup_entities()
    assert gemmi.one_letter_code(st.entities[0].full_sequence) == query
    assert [ch.name for ch in st[0]] == ["A"]
    # The 8 residues the template lacks have no atoms; the rest do.
    assert len(st[0]["A"]) == len(query) - 8


def test_no_templates_unchanged(tmp_path):
    fasta = _write(tmp_path / "pair.fasta", f">t\n{TARGET}\n>b\n{BINDER}\n")
    spec = mrfs.make_rf3_fold_spec(fasta, "x", out_dir=tmp_path)
    assert "template_selection" not in spec and "msa_paths" not in spec
    assert [c["chain_id"] for c in spec["components"]] == ["A", "B"]


def test_folding_spec_adds_dna_rna_ptm_glycan_ion_and_bonds(tmp_path):
    import json

    fasta = _write(tmp_path / "pair.fasta", f">t\n{TARGET}\n>b\n{BINDER}\n")
    spec_json = _write(tmp_path / "spec.json", json.dumps({
        "name": "x",
        "sequences": [
            {"protein": {"id": "A", "sequence": TARGET, "modifications": [{"ptmType": "TPO", "ptmPosition": 3}]}},
            {"protein": {"id": "B", "sequence": BINDER}},
            {"dna": {"id": "C", "sequence": "ACGT"}},
            {"rna": {"id": "D", "sequence": "AUGC"}},
            {"ligand": {"id": "E", "ccdCodes": ["NAG", "NAG", "BMA"]}},
            {"ligand": {"id": "F", "ccdCodes": ["ZN"]}},
        ],
        "bondedAtomPairs": [
            [["A", 1, "N"], ["E", 1, "C1"]],
            [["E", 1, "O4"], ["E", 2, "C1"]],
            [["E", 2, "O4"], ["E", 3, "C1"]],
        ],
    }))
    out = mrfs.make_rf3_fold_spec(fasta, "x", out_dir=tmp_path, spec_path=spec_json)
    comps = out["components"]
    assert comps[0]["seq"].startswith("AF(TPO)")
    assert comps[2] == {"seq": "ACGT", "chain_id": "C", "chain_type": "polydeoxyribonucleotide", "is_polymer": True}
    assert comps[3] == {"seq": "AUGC", "chain_id": "D", "chain_type": "polyribonucleotide", "is_polymer": True}
    assert [c["ccd_code"] for c in comps[4:7]] == ["NAG", "NAG", "BMA"]
    assert [c["chain_id"] for c in comps[4:7]] == ["E", "F", "G"]
    assert comps[7] == {"ccd_code": "ZN", "chain_id": "H", "chain_type": "non-polymer", "is_polymer": False}
    assert out["bonds"] == [
        ["A/ALA/1/N", "E/NAG/1/C1"],
        ["E/NAG/1/O4", "F/NAG/1/C1"],
        ["F/NAG/1/O4", "G/BMA/1/C1"],
    ]


def test_folding_spec_smiles_bond_gated_by_on_unsupported(tmp_path):
    import json

    fasta = _write(tmp_path / "pair.fasta", f">t\n{TARGET}\n")
    spec_json = _write(tmp_path / "spec.json", json.dumps({
        "name": "x",
        "sequences": [
            {"protein": {"id": "A", "sequence": TARGET}},
            {"ligand": {"id": "L", "smiles": "CCO"}},
        ],
        "bondedAtomPairs": [[["A", 1, "N"], ["L", 1, "C1"]]],
    }))
    with pytest.raises(ValueError, match="SMILES"):
        mrfs.make_rf3_fold_spec(fasta, "x", out_dir=tmp_path, spec_path=spec_json)
    out = mrfs.make_rf3_fold_spec(fasta, "x", out_dir=tmp_path, spec_path=spec_json, on_unsupported="drop")
    assert "bonds" not in out
    assert out["components"][1]["smiles"] == "CCO"
