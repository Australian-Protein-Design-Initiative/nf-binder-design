#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = ["pytest", "biopython", "gemmi"]
# ///

"""Acceptance tests for plans/refold-target-source.md."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import gemmi
import pytest

_ROOT = Path(__file__).resolve().parents[2]
_BIN = _ROOT / "bin"


def _load(rel_path: str, name: str):
    spec = importlib.util.spec_from_file_location(name, _BIN / rel_path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


norm_mod = _load("refold/normalize_spec_cif.py", "normalize_spec_cif_ts")
prepare_mod = _load("refold/prepare_inputs.py", "prepare_inputs_ts")
check_mod = _load("refold/check_spec_bonds.py", "check_spec_bonds_ts")
extract_mod = _load("refold/extract_target_spec_cif.py", "extract_target_spec_cif_ts")
cs_mod = _load("pulldown/complex_structures.py", "complex_structures_ts")
p2f_mod = _load("pdb_to_fasta.py", "pdb_to_fasta_ts")

sys.path.insert(0, str(_BIN / "fold"))
import entity_report as er_mod  # noqa: E402
import fold_spec as fs_mod  # noqa: E402
import make_openfold3_input as of3_mod  # noqa: E402


def _make_poly_chain(name: str, resnames: list[str], etype=gemmi.EntityType.Polymer, het="A") -> gemmi.Chain:
    ch = gemmi.Chain(name)
    for i, rn in enumerate(resnames, start=1):
        res = gemmi.Residue()
        res.name = rn
        res.seqid = gemmi.SeqId(i, " ")
        res.entity_type = etype
        res.het_flag = het
        res.subchain = name
        atom = gemmi.Atom()
        atom.name = "CA" if etype == gemmi.EntityType.Polymer else "C1"
        atom.element = gemmi.Element("C")
        atom.pos = gemmi.Position(float(i) * 3.8, 0.0, 0.0)
        res.add_atom(atom)
        ch.add_residue(res)
    return ch


def _spec_from_normalized_cif(norm_cif: Path) -> dict:
    """Minimal AF3-dialect spec builder matching pxm label_asym_id keying."""
    st = gemmi.read_structure(str(norm_cif))
    seqs = []
    seen_subs = set()
    for ch in st[0]:
        for sc in ch.subchains():
            sid = sc.subchain_id()
            if not sid or sid in seen_subs:
                continue
            residues = list(sc)
            if not residues or all(r.entity_type == gemmi.EntityType.Water for r in residues):
                continue
            seen_subs.add(sid)
            ptype = sc.check_polymer_type()
            if ptype in (gemmi.PolymerType.PeptideL, gemmi.PolymerType.PeptideD):
                one = "".join(
                    gemmi.find_tabulated_residue(r.name).one_letter_code.upper() or "X"
                    for r in residues
                )
                seqs.append({"protein": {"id": sid, "sequence": one}})
            elif ptype in (gemmi.PolymerType.Dna, gemmi.PolymerType.Rna):
                seqs.append({"dna" if ptype == gemmi.PolymerType.Dna else "rna": {"id": sid, "sequence": "A" * len(residues)}})
            else:
                seqs.append({"ligand": {"id": sid, "ccdCodes": [r.name for r in residues]}})
    return {"sequences": seqs}


def test_7zkm_author_label_separation_no_duplicate_target_record(tmp_path: Path, monkeypatch):
    cif_7zkm = _ROOT / "tests/e2e/pdb_traps/7ZKM.cif.gz"
    norm_out = tmp_path / "7zkm_norm.cif"
    norm_mod.normalize_spec_cif(cif_7zkm, norm_out)
    cmap = norm_mod.extract_auth_to_label_chain_map(norm_out)
    # Author H maps to a polymer label_asym_id distinct from ligand JL0's label.
    assert "H" in cmap and "L" in cmap
    # Non-polymer ligand chain map entries must exist alongside polymer entries.
    assert any(not isinstance(v, list) and v != k for k, v in cmap.items())

    cmap_file = tmp_path / "chain_map.json"
    cmap_file.write_text(json.dumps(cmap))
    spec_data = _spec_from_normalized_cif(norm_out)
    spec_file = tmp_path / "spec.json"
    spec_file.write_text(json.dumps(spec_data))

    run_dir = tmp_path / "run"
    run_dir.mkdir()
    monkeypatch.chdir(run_dir)
    monkeypatch.setattr(
        "sys.argv",
        [
            "x", str(cif_7zkm),
            "--binder-chain", "L",
            "--target-chain", "H",
            "--spec", str(spec_file),
            "--spec-chain-map", str(cmap_file),
            "--entities-missing-from", "af2",
            "--on-unsupported", "drop",
        ],
    )
    assert prepare_mod.main() == 0
    headers = [ln for ln in (run_dir / "targets.fasta").read_text().splitlines() if ln.startswith(">")]
    assert len(headers) == 1
    assert headers == [">target"]
    tc_rows = (run_dir / "target_chains.tsv").read_text().splitlines()
    assert len(tc_rows) == 2


def test_1fzj_non_polymer_chain_map_producer_and_consumer(tmp_path: Path, monkeypatch):
    cif_1fzj = _ROOT / "tests/e2e/pdb_traps/1FZJ.cif.gz"
    norm_out = tmp_path / "1fzj_norm.cif"
    norm_mod.normalize_spec_cif(cif_1fzj, norm_out)
    cmap = norm_mod.extract_auth_to_label_chain_map(norm_out)
    # 1FZJ author chain C is a glycan whose label_asym_id is D.
    assert "C" in cmap
    c_mapped = cmap["C"] if isinstance(cmap["C"], list) else [cmap["C"]]
    assert "D" in c_mapped

    cmap_file = tmp_path / "chain_map.json"
    cmap_file.write_text(json.dumps(cmap))
    spec_data = _spec_from_normalized_cif(norm_out)
    spec_file = tmp_path / "spec.json"
    spec_file.write_text(json.dumps(spec_data))

    run_dir = tmp_path / "run"
    run_dir.mkdir()
    monkeypatch.chdir(run_dir)
    monkeypatch.setattr(
        "sys.argv",
        [
            "x", str(cif_1fzj),
            "--binder-chain", "P",
            "--target-chain", "A,B,C",
            "--spec", str(spec_file),
            "--spec-chain-map", str(cmap_file),
            "--entities-missing-from", "",
            "--on-unsupported", "error",
        ],
    )
    assert prepare_mod.main() == 0
    assert (run_dir / "dropped_chains.txt").read_text().strip() == ""
    headers = [ln for ln in (run_dir / "targets.fasta").read_text().splitlines() if ln.startswith(">")]
    assert headers == [">target_A", ">target_B"]


def test_check_spec_bonds_handles_list_chain_map_values(tmp_path: Path):
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": "ASA", "modifications": [{"ptmType": "SEP", "ptmPosition": 2}]}},
            {"ligand": {"id": "X", "ccdCodes": ["ZN"]}},
        ],
        "bondedAtomPairs": [],
    }
    spec_path = tmp_path / "spec.json"
    spec_path.write_text(json.dumps(spec))
    cmap_path = tmp_path / "cmap.json"
    cmap_path.write_text(json.dumps({"B": ["X", "A"]}))
    out_report = tmp_path / "check.json"

    argv_bak = sys.argv[:]
    try:
        sys.argv = [
            "check_spec_bonds.py", str(spec_path),
            "--strip-binder-chemistry", "B",
            "--chain-map", str(cmap_path),
            "--on-unsupported", "drop",
            "--report", str(out_report),
        ]
        assert check_mod.main() == 0
    finally:
        sys.argv = argv_bak
    updated = json.loads(spec_path.read_text())
    assert "modifications" not in updated["sequences"][0]["protein"]


def test_build_overlay_rejects_extra_run_target_slot():
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": "MKNYTFRCLQMSSFANRCLQM"}},
            {"protein": {"id": "B", "sequence": "ACDEFGHIKLM"}},
        ]
    }
    with pytest.raises(ValueError, match="Fold target chain"):
        fs_mod.build_overlay(
            spec,
            ["MKNYTFRCLQMSSFANRCLQM", "GGGGGGGGGGG", "ACDEFGHIKLM"],
            n_target_chains=2,
            spec_binder_chains=["B"],
            require_target_match=True,
        )


def _write_simple_cif(path: Path, prot_a: list[str], dna_seq: list[str], bond_res1: int | None = None) -> None:
    st = gemmi.Structure()
    st.name = path.stem
    m = gemmi.Model("1")
    m.add_chain(_make_poly_chain("A", prot_a))
    m.add_chain(_make_poly_chain("B", ["GLY", "ALA", "VAL"]))
    m.add_chain(_make_poly_chain("C", dna_seq))
    st.add_model(m)
    if bond_res1 is not None:
        conn = gemmi.Connection()
        conn.name = "c1"
        conn.type = gemmi.ConnectionType.Covale
        conn.partner1 = gemmi.AtomAddress("A", gemmi.SeqId(bond_res1, " "), prot_a[bond_res1 - 1], "C1")
        conn.partner2 = gemmi.AtomAddress("C", gemmi.SeqId(1, " "), dna_seq[0], "C1")
        st.connections.append(conn)
    st.setup_entities()
    st.assign_label_seq_id(force=True)
    st.make_mmcif_document().write_file(str(path))


def test_chemistry_signature_rejects_order_ptm_pos_and_bond_endpoint_both_orders(tmp_path: Path):
    at_cif = tmp_path / "at.cif"
    ta_cif = tmp_path / "ta.cif"
    _write_simple_cif(at_cif, ["ALA", "SER", "GLY", "SER"], ["DA", "DT"])
    _write_simple_cif(ta_cif, ["ALA", "SER", "GLY", "SER"], ["DT", "DA"])
    with pytest.raises(SystemExit):
        prepare_mod.check_target_chemistry_consistency([at_cif, ta_cif], ["B"], {"at", "ta"})
    with pytest.raises(SystemExit):
        prepare_mod.check_target_chemistry_consistency([ta_cif, at_cif], ["B"], {"at", "ta"})

    ptm2 = tmp_path / "ptm2.cif"
    ptm4 = tmp_path / "ptm4.cif"
    _write_simple_cif(ptm2, ["ALA", "SEP", "GLY", "SER"], ["DA"])
    _write_simple_cif(ptm4, ["ALA", "SER", "GLY", "SEP"], ["DA"])
    with pytest.raises(SystemExit):
        prepare_mod.check_target_chemistry_consistency([ptm2, ptm4], ["B"], {"ptm2", "ptm4"})
    with pytest.raises(SystemExit):
        prepare_mod.check_target_chemistry_consistency([ptm4, ptm2], ["B"], {"ptm2", "ptm4"})

    b1 = tmp_path / "b1.cif"
    b2 = tmp_path / "b2.cif"
    _write_simple_cif(b1, ["ALA", "SER", "GLY", "SER"], ["DA"], bond_res1=1)
    _write_simple_cif(b2, ["ALA", "SER", "GLY", "SER"], ["DA"], bond_res1=3)
    with pytest.raises(SystemExit):
        prepare_mod.check_target_chemistry_consistency([b1, b2], ["B"], {"b1", "b2"})
    with pytest.raises(SystemExit):
        prepare_mod.check_target_chemistry_consistency([b2, b1], ["B"], {"b1", "b2"})


def test_extract_target_spec_recovers_missing_v8p_from_6xng_original(tmp_path: Path):
    orig = _ROOT / "tests/e2e/6xng_glyco/6xng_design_target_glyco.cif"
    design_no_v8p = _ROOT / "examples/6xng-rfd4-glyco/6xng_design_target_glyco.cif"
    out_cif = tmp_path / "extracted.cif"
    report = extract_mod.extract_target_spec_cif(
        original_path=orig,
        design_path=design_no_v8p,
        target_chains=["A", "C", "D"],
        binder_chains=["B"],
        out_path=out_cif,
    )
    assert report["target_source"] == "original_target"
    assert "V8P" in report["recovered_from_original"]
    st = gemmi.read_structure(str(out_cif))
    resnames = {r.name for ch in st[0] for r in ch}
    assert "V8P" in resnames
    assert "NAG" in resnames
    assert "BMA" in resnames
    # Ensure PDB design with the same target proteins also recovers V8P.
    design_pdb = tmp_path / "design.pdb"
    gemmi.read_structure(str(design_no_v8p)).write_pdb(str(design_pdb))
    out_cif_pdb = tmp_path / "extracted_pdb.cif"
    report_pdb = extract_mod.extract_target_spec_cif(
        original_path=orig,
        design_path=design_pdb,
        target_chains=["A", "C", "D"],
        binder_chains=["B"],
        out_path=out_cif_pdb,
    )
    assert "V8P" in report_pdb["recovered_from_original"]


def test_extract_target_spec_crops_and_excludes_unrelated_chain(tmp_path: Path):
    orig = gemmi.Structure()
    orig.name = "orig"
    m = gemmi.Model("1")
    full_a = _make_poly_chain("A", ["MET", "ALA", "GLY", "SER", "VAL", "LEU", "LYS"])
    # Place unrelated chain Z far away (> 50 A).
    far_z = _make_poly_chain("Z", ["ALA", "ALA", "ALA"])
    for r in far_z:
        for at in r:
            at.pos = gemmi.Position(at.pos.x + 100.0, 0.0, 0.0)
    far_lig = _make_poly_chain("L", ["ATP"], etype=gemmi.EntityType.NonPolymer, het="H")
    far_lig[0][0].pos = gemmi.Position(200.0, 0.0, 0.0)
    m.add_chain(full_a)
    m.add_chain(far_z)
    m.add_chain(far_lig)
    orig.add_model(m)
    orig.setup_entities()
    orig_path = tmp_path / "orig.cif"
    orig.make_mmcif_document().write_file(str(orig_path))

    # Design only keeps residues 2..5 (ALA-GLY-SER-VAL) of A.
    des = gemmi.Structure()
    des.name = "des"
    dm = gemmi.Model("1")
    dm.add_chain(_make_poly_chain("A", ["ALA", "GLY", "SER", "VAL"]))
    dm.add_chain(_make_poly_chain("B", ["GLY", "GLY", "GLY"]))
    des.add_model(dm)
    des.setup_entities()
    des_path = tmp_path / "des.cif"
    des.make_mmcif_document().write_file(str(des_path))

    out_cif = tmp_path / "cropped.cif"
    extract_mod.extract_target_spec_cif(orig_path, des_path, ["A"], ["B"], out_cif)
    st = gemmi.read_structure(str(out_cif))
    chains = [c.name for c in st[0]]
    assert chains == ["A"]
    assert [r.name for r in st[0]["A"]] == ["ALA", "GLY", "SER", "VAL"]

    # Unmatched design target chain must fail.
    bad_des = gemmi.Structure()
    bdm = gemmi.Model("1")
    bdm.add_chain(_make_poly_chain("A", ["TRP", "TRP", "TRP", "TRP"]))
    bad_des.add_model(bdm)
    bad_path = tmp_path / "bad.cif"
    bad_des.make_mmcif_document().write_file(str(bad_path))
    with pytest.raises(ValueError, match="did not match"):
        extract_mod.extract_target_spec_cif(orig_path, bad_path, ["A"], ["B"], tmp_path / "nope.cif")


def test_openfold3_retains_dna_when_dna_bond_dropped_matches_entity_report(tmp_path: Path):
    fasta = tmp_path / "pair.fasta"
    fasta.write_text(">t\nACDEFGHIKL\n>b\nGGGGGGGGGG\n")
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": "ACDEFGHIKL"}},
            {"protein": {"id": "B", "sequence": "GGGGGGGGGG"}},
            {"dna": {"id": "Q", "sequence": "ATCG"}},
        ],
        "bondedAtomPairs": [[["A", 1, "CA"], ["Q", 1, "C1"]]],
    }
    spec_path = tmp_path / "spec.json"
    spec_path.write_text(json.dumps(spec))

    with pytest.raises(ValueError, match="nucleic-acid covalent bond"):
        of3_mod.make_openfold3_input(
            fasta, "x", out_dir=tmp_path, spec_path=spec_path,
            on_unsupported="error", n_target_chains=1, spec_binder_chains=["B"],
        )
    out = of3_mod.make_openfold3_input(
        fasta, "x", out_dir=tmp_path, spec_path=spec_path,
        on_unsupported="drop", n_target_chains=1, spec_binder_chains=["B"],
    )
    chains = out["queries"]["x"]["chains"]
    assert any(c["molecule_type"] == "dna" for c in chains)

    rows = {r["engine"]: r for r in er_mod.build_entity_report(["openfold3", "af3"], spec_path)}
    assert rows["openfold3"]["status"] == "partial"
    assert rows["openfold3"]["dropped_chains"] == ""
    assert "nucleic_acid_bonds" in rows["openfold3"]["dropped_features"]
    assert rows["af3"]["status"] == "full"


def test_target_structure_override_preserves_full_replacement_without_cropping(tmp_path: Path, monkeypatch):
    # Design only has a short 4-aa target slice (chain A); replacement FASTA has two
    # full-length chains (A: 12 aa, X: 8 aa). None of the replacement records may be cropped.
    d_dir = tmp_path / "designs"
    d_dir.mkdir()
    (d_dir / "d0.pdb").write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 50.00           C\n"
        "ATOM      2  CA  GLY A   2       3.800   0.000   0.000  1.00 50.00           C\n"
        "ATOM      3  CA  SER A   3       7.600   0.000   0.000  1.00 50.00           C\n"
        "ATOM      4  CA  VAL A   4      11.400   0.000   0.000  1.00 50.00           C\n"
        "ATOM      5  CA  GLY B   1      20.000   0.000   0.000  1.00 50.00           C\n"
        "END\n"
    )
    repl_fa = tmp_path / "replacement.fasta"
    repl_fa.write_text(">A\nMMAGSVLLKKRR\n>X\nACDEFGHI\n")

    run_dir = tmp_path / "run"
    run_dir.mkdir()
    monkeypatch.chdir(run_dir)
    monkeypatch.setattr(
        "sys.argv",
        [
            "x", str(d_dir),
            "--binder-chain", "B",
            "--target-chain", "A",
            "--target-fasta", str(repl_fa),
            "--target-structure-override",
            "--entities-missing-from", "",
            "--on-unsupported", "error",
        ],
    )
    assert prepare_mod.main() == 0
    lines = (run_dir / "targets.fasta").read_text().splitlines()
    assert lines == [">target_A", "MMAGSVLLKKRR", ">target_X", "ACDEFGHI"]
    tc_lines = (run_dir / "target_chains.tsv").read_text().splitlines()
    assert tc_lines == ["record_id\tdesign_chain", "target\tA"]
