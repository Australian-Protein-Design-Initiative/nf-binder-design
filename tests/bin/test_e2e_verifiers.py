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


def test_entity_report_verifier_rejects_wrong_chain_ids(tmp_path: Path) -> None:
    pytest.importorskip("gemmi")
    path = Path(__file__).resolve().parents[1] / "e2e" / "pdb_traps" / "verify.py"
    mod = _load_mod(path, "verify_entity_report")
    check = mod.VerifyPdbTrapsE2E("test_entity_report")
    check.outdir = tmp_path
    check.case = "7zkm"
    check.engines = ["openfold3"]
    report = tmp_path / "fold" / "entity_report.tsv"
    report.parent.mkdir()
    header = "engine\tstatus\tdropped_chains\tdropped_features\tnotes\n"
    row = "openfold3\tpartial\tE,F,H,I,K,L\tcovalent_ligand_bonds,polymer_bonds\t\n"
    report.write_text(header + row)
    check.test_entity_report()
    for bad in (row.replace("H,I", "B,I"), row.replace("E,F", "C,D,E,F"), row + row):
        report.write_text(header + bad)
        with pytest.raises(AssertionError):
            check.test_entity_report()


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


def test_refold_identity_verifier_fails_on_rejected_design_or_wrong_engine_or_duplicate_binder(tmp_path: Path) -> None:
    pytest.importorskip("gemmi")
    import gemmi

    repo = Path(__file__).resolve().parents[2]
    multichain = _load_mod(
        repo / "tests" / "e2e" / "multichain_refold_pipelines" / "verify.py",
        "verify_multichain_refold",
    )
    fold_asm = _load_mod(repo / "tests" / "e2e" / "fold_assembly" / "verify.py", "verify_fold_asm")
    e2e_checks = _load_mod(repo / "tests" / "e2e" / "e2e_checks.py", "e2e_checks")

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
    with pytest.raises(AssertionError, match="sample_scores IDs"):
        multichain.VerifyMultichainRefoldPipelineE2E("test_score_tables").test_score_tables()

    # 2. Cross-engine prediction path (boltz row pointing to af3_...cif) -> must fail.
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
        st.add_entity_types(overwrite=True)
        st.assign_subchains(force=False)
        st.ensure_entities()
        st.add_entity_ids(overwrite=True)
        st.make_mmcif_document().write_file(str(out_p))

    res3 = {
        "M": "MET", "D": "ASP", "E": "GLU", "L": "LEU", "K": "LYS",
        "A": "ALA", "G": "GLY", "S": "SER", "P": "PRO", "R": "ARG", "T": "THR",
    }
    _write_cif(pred_complex / "af3_target_and_sel_1_model.cif", [("A", 10), ("B", "AAAA")])
    _write_cif(pred_mono / "boltz_sel_1_model_0.cif", [("A", "AAAA")])
    (refold_dir / "refold_sample_scores.tsv").write_text(
        "id\ttool\tbatch\tmodel\tpair_id\tseed\tpredictions_file\tsequence\n"
        "sel_1\tboltz\t1\t0\ttarget_and_sel_1\t42\tcomplex/af3_target_and_sel_1_model.cif\tAAAA\n"
    )
    with pytest.raises(AssertionError, match="does not match engine prefix"):
        e2e_checks.assert_refold_sample_identity(
            multichain.VerifyMultichainRefoldPipelineE2E("test_score_tables"),
            refold_dir,
            ["boltz"],
            ("B",),
        )

    # 3. Duplicate binder in fold_pulldown fails specifically on distinctness, while 2 distinct pass.
    pd_dir = tmp_path / "fold_pulldown" / "predictions"
    pd_dir.mkdir(parents=True)
    seq_a = "MDEELKKAEEELKKAKELGKSPEELKKAEEELKKAKELGKSPEELKKAEEELKKAKELGK"
    seq_b = "MSEEALRKAEEALRKAEEAGKTPEEALRKAEEALRKAEEAGKTPEEALRKAEEALRKAEE"

    _write_cif(pd_dir / "openfold3_p1.cif", [("A", 175), ("B", 113), ("C", 111), ("D", seq_a), ("H", ["V8P"])])
    p2 = pd_dir / "openfold3_p2.cif"
    _write_cif(p2, [("A", 175), ("B", 113), ("C", 111), ("D", seq_a), ("H", ["V8P"])])

    fold_asm.VerifyFoldAssemblyE2E.outdir = tmp_path
    fold_asm.VerifyFoldAssemblyE2E.mode = "fold_pulldown"
    fold_asm.VerifyFoldAssemblyE2E.engines = ["openfold3"]
    with pytest.raises(AssertionError, match="expected distinct pulldown binder sequences"):
        fold_asm.VerifyFoldAssemblyE2E("test_predicted_cifs_and_bonds").test_predicted_cifs_and_bonds()

    # Passing control with minibinder_a + minibinder_b.
    _write_cif(p2, [("A", 175), ("B", 113), ("C", 111), ("D", seq_b), ("H", ["V8P"])])
    fold_asm.VerifyFoldAssemblyE2E("test_predicted_cifs_and_bonds").test_predicted_cifs_and_bonds()


def test_translated_spec_endpoints_and_ptms_across_engine_builders(tmp_path: Path) -> None:
    import sys

    repo = Path(__file__).resolve().parents[2]
    bin_fold = repo / "bin" / "fold"
    if str(bin_fold) not in sys.path:
        sys.path.insert(0, str(bin_fold))

    target = "KCNDT"
    binder = "AAASS"
    fasta = tmp_path / "pair.fasta"
    fasta.write_text(f">target\n{target}\n>binder\n{binder}\n")
    spec_path = tmp_path / "spec.json"
    spec_path.write_text(json.dumps({
        "sequences": [
            {"protein": {"id": "A", "sequence": "KCNDT", "modifications": [{"ptmType": "SEP", "ptmPosition": 4}]}},
            {"protein": {"id": "B", "sequence": binder}},
            {"ligand": {"id": "E", "ccdCodes": ["NAG"]}},
        ],
        "bondedAtomPairs": [[["A", 3, "ND2"], ["E", 1, "C1"]]],
    }))

    af3 = _load_mod(bin_fold / "make_af3_input.py", "make_af3_input")
    px = _load_mod(bin_fold / "make_protenix_input.py", "make_protenix_input")
    bz = _load_mod(bin_fold / "make_boltz_complex_yaml.py", "make_boltz_complex_yaml")
    rf3 = _load_mod(bin_fold / "make_rf3_fold_spec.py", "make_rf3_fold_spec")
    chai = _load_mod(bin_fold / "make_chai1_input.py", "make_chai1_input")

    for sub in ("af3", "af3_b", "px", "rf3"):
        (tmp_path / sub).mkdir()

    af3_out = af3.make_af3_input(fasta, "x", tmp_path / "af3", seed=1, spec_path=spec_path, n_target_chains=1, spec_binder_chains=["B"])
    assert af3_out["sequences"][0]["protein"]["modifications"] == [{"ptmType": "SEP", "ptmPosition": 4}]
    assert af3_out["bondedAtomPairs"] == [[["A", 3, "ND2"], ["C", 1, "C1"]]]

    px_out = px.make_protenix_input(fasta, "x", out_dir=tmp_path / "px", spec_path=spec_path, n_target_chains=1, spec_binder_chains=["B"])
    assert px_out["sequences"][0]["proteinChain"]["modifications"] == [{"ptmType": "CCD_SEP", "ptmPosition": 4}]
    assert px_out["covalent_bonds"] == [{"entity1": "1", "copy1": 1, "position1": "3", "atom1": "ND2", "entity2": "3", "copy2": 1, "position2": "1", "atom2": "C1"}]

    bz_out = bz.make_boltz_complex_yaml(fasta, use_msa_server=True, spec_path=spec_path, n_target_chains=1, spec_binder_chains=["B"])
    assert bz_out["sequences"][0]["protein"]["modifications"] == [{"position": 4, "ccd": "SEP"}]
    assert bz_out["constraints"] == [{"bond": {"atom1": ["A", 3, "ND2"], "atom2": ["C", 1, "C1"]}}]

    rf3_out = rf3.make_rf3_fold_spec(fasta, "x", out_dir=tmp_path / "rf3", spec_path=spec_path, n_target_chains=1, spec_binder_chains=["B"])
    assert "(SEP)" in rf3_out["components"][0]["seq"]
    assert rf3_out["bonds"] == [["A/ASN/3/ND2", "C/NAG/1/C1"]]

    chai_fa, chai_re, _, _ = chai.make_chai1_input(fasta, spec_path=spec_path, n_target_chains=1, spec_binder_chains=["B"])
    assert "KCN(SEP)T" in chai_fa
    assert chai_re is not None and "A,N3@ND2,C,@C1,covalent" in chai_re

    # Altering one bond endpoint in spec must change every translated builder output.
    bad_spec = json.loads(spec_path.read_text())
    bad_spec["bondedAtomPairs"] = [[["A", 2, "SG"], ["E", 1, "C1"]]]
    spec_path.write_text(json.dumps(bad_spec))
    af3_bad = af3.make_af3_input(fasta, "x", tmp_path / "af3_b", seed=1, spec_path=spec_path, n_target_chains=1, spec_binder_chains=["B"])
    assert af3_bad["bondedAtomPairs"] != af3_out["bondedAtomPairs"]
