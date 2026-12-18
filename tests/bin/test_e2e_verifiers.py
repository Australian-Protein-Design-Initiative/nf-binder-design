#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = ["pytest", "gemmi"]
# ///

"""Negative regression checks ensuring E2E verifiers catch subtle scientific/identity errors."""

import importlib.util
import json
from pathlib import Path

import pytest


def _load_mod(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_pdb_traps_verifier_fails_when_bond_endpoint_substituted(tmp_path: Path) -> None:
    pytest.importorskip("gemmi")
    repo = Path(__file__).resolve().parents[2]
    mod = _load_mod(repo / "tests" / "e2e" / "pdb_traps" / "verify.py", "verify_pdb_traps")

    in_dir = tmp_path / "fold" / "input"
    in_dir.mkdir(parents=True)
    cfg = mod.CASE_SPECS["6gsg"]
    # Substitute residue 47 -> 48 on one disulphide while keeping the exact bond count (13).
    altered_bonds = [list(b) for b in cfg["expected_bonds"]]
    altered_bonds[0] = [["A", 48, "SG"], ["A", 379, "SG"]]
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": "M" * 383, "modifications": [{"ptmPosition": 13, "ptmType": "SEP"}]}},
            {"ligand": {"id": ["C", "D"], "ccdCodes": ["CU"]}},
            {"ligand": {"id": "H", "ccdCodes": ["RCO"]}},
        ],
        "bondedAtomPairs": altered_bonds,
    }
    (in_dir / "fold_spec.json").write_text(json.dumps(spec))
    (in_dir / "fold_spec_bond_check.json").write_text(json.dumps({"errors": []}))
    (in_dir / "fold_spec_drops.json").write_text(json.dumps({"dropped": []}))

    mod.VerifyPdbTrapsE2E.outdir = tmp_path
    mod.VerifyPdbTrapsE2E.case = "6gsg"
    mod.VerifyPdbTrapsE2E.engines = ["af3"]
    with pytest.raises(AssertionError):
        mod.VerifyPdbTrapsE2E("test_spec_and_bond_check").test_spec_and_bond_check()


def test_refold_identity_verifier_fails_on_rejected_design_score_or_duplicate_pulldown_binder(tmp_path: Path) -> None:
    pytest.importorskip("gemmi")
    repo = Path(__file__).resolve().parents[2]
    multichain = _load_mod(
        repo / "tests" / "e2e" / "multichain_refold_pipelines" / "verify.py",
        "verify_multichain_refold",
    )
    fold_asm = _load_mod(repo / "tests" / "e2e" / "fold_assembly" / "verify.py", "verify_fold_asm")

    # 1. Rejected design scored while selected design has no score -> must fail.
    refold_dir = tmp_path / "germinal" / "refold"
    in_dir = refold_dir / "input"
    bf_dir = in_dir / "binder_fastas"
    pred_complex = refold_dir / "predictions" / "complex"
    pred_mono = refold_dir / "predictions" / "monomer"
    for d in (bf_dir, pred_complex, pred_mono):
        d.mkdir(parents=True)
    (bf_dir / "sel_1.fasta").write_text(">sel_1\nAAAA\n")
    (refold_dir / "refold_selection.tsv").write_text(
        "design_id\trefold_selection\nsel_1\tselected\nrej_2\trejected\n"
    )
    (refold_dir / "refold_sample_scores.tsv").write_text(
        "id\ttool\tbatch\tmodel\tpair_id\tseed\tpredictions_file\tsequence\n"
        "rej_2\tboltz\t1\t0\ttarget_and_rej_2\t42\tcomplex/boltz_target_and_rej_2_model_0.cif\tAAAA\n"
    )
    multichain.VerifyMultichainRefoldPipelineE2E.outdir = tmp_path
    multichain.VerifyMultichainRefoldPipelineE2E.method = "germinal"
    multichain.VerifyMultichainRefoldPipelineE2E.engines = ["boltz"]
    with pytest.raises(AssertionError):
        multichain.VerifyMultichainRefoldPipelineE2E("test_score_tables").test_score_tables()

    # 2. Fold pulldown CIFs containing only one distinct binder sequence (repeated twice) -> must fail.
    import gemmi

    pd_dir = tmp_path / "fold_pulldown" / "predictions"
    pd_dir.mkdir(parents=True)
    seq_a = "MDEELKKAEEELKKAKELGKSPEELKKAEEELKKAKELGKSPEELKKAEEELKKAKELGK"
    res3 = {
        "M": "MET", "D": "ASP", "E": "GLU", "L": "LEU", "K": "LYS",
        "A": "ALA", "G": "GLY", "S": "SER", "P": "PRO",
    }

    def _write_cif(out_p: Path, chain_specs):
        st = gemmi.Structure()
        model = gemmi.Model("1")
        for cid, spec_val in chain_specs:
            ch = gemmi.Chain(cid)
            rnames = (
                ["ALA"] * spec_val
                if isinstance(spec_val, int)
                else (spec_val if isinstance(spec_val, list) else [res3[aa] for aa in spec_val])
            )
            for idx, rname in enumerate(rnames, start=1):
                r = gemmi.Residue()
                r.name = rname
                r.seqid = gemmi.SeqId(str(idx))
                r.subchain = cid
                a = gemmi.Atom()
                a.name = "CA"
                a.element = gemmi.Element("C")
                r.add_atom(a)
                ch.add_residue(r)
            model.add_chain(ch)
        st.add_model(model)
        st.make_mmcif_document().write_file(str(out_p))

    _write_cif(pd_dir / "openfold3_p1.cif", [("A", 175), ("B", 113), ("C", 111), ("D", seq_a), ("H", ["V8P"])])
    _write_cif(pd_dir / "openfold3_p2.cif", [("A", 175), ("B", 113), ("C", 111), ("D", seq_a), ("H", ["V8P"])])

    fold_asm.VerifyFoldAssemblyE2E.outdir = tmp_path
    fold_asm.VerifyFoldAssemblyE2E.mode = "fold_pulldown"
    fold_asm.VerifyFoldAssemblyE2E.engines = ["openfold3"]
    with pytest.raises(AssertionError):
        fold_asm.VerifyFoldAssemblyE2E("test_predicted_cifs_and_bonds").test_predicted_cifs_and_bonds()
