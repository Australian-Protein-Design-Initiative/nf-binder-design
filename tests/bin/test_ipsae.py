#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = ["pytest", "numpy"]
# ///

"""Tests for bin/ipsae.py helpers (structure extension detection, AF2 list-wrapped
PAE JSON, Protenix / OpenFold3 key aliases and OpenFold3 summaries)."""

import importlib.util
from pathlib import Path

_MODPATH = Path(__file__).resolve().parents[2] / "bin" / "ipsae.py"
_spec = importlib.util.spec_from_file_location("ipsae", _MODPATH)
ipsae = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ipsae)


def test_unwrap_af2_list_wrapped_pae():
    inner = {"predicted_aligned_error": [[0.1, 0.2], [0.2, 0.1]]}
    assert ipsae.unwrap_json_object([inner]) == inner
    assert ipsae.unwrap_json_object(inner) is inner


def test_normalize_protenix_full_data_keys():
    raw = {"atom_plddt": [0.9, 0.8], "token_pair_pae": [[0.1, 1.0], [1.0, 0.1]]}
    out = ipsae.normalize_token_pae_json(raw)
    assert out["atom_plddts"] == [0.9, 0.8]
    assert out["pae"] == [[0.1, 1.0], [1.0, 0.1]]
    # AF3/RF3 names are left alone
    already = {"atom_plddts": [50.0], "pae": [[0.0]]}
    assert ipsae.normalize_token_pae_json(already)["atom_plddts"] == [50.0]


def test_summary_confidences_path_protenix(tmp_path):
    pae = tmp_path / "cx_full_data_sample_0.json"
    summary = tmp_path / "cx_summary_confidence_sample_0.json"
    pae.write_text("{}")
    summary.write_text("{}")
    got = ipsae.summary_confidences_path(str(pae))
    assert Path(got).name == "cx_summary_confidence_sample_0.json"


def test_normalize_openfold3_plddt_key():
    raw = {"plddt": [91.0, 88.0], "pde": [[0.1]], "pae": [[0.2]]}
    assert ipsae.normalize_token_pae_json(raw)["atom_plddts"] == [91.0, 88.0]


def test_openfold3_format_detected_from_aggregated_sibling(tmp_path):
    pae = tmp_path / "cx_seed_42_sample_1_confidences.json"
    agg = tmp_path / "cx_seed_42_sample_1_confidences_aggregated.json"
    pae.write_text("{}")
    assert ipsae.resolve_input_format("auto", "cx_seed_42_sample_1_model.cif", str(pae)) == "af3"
    agg.write_text("{}")
    assert ipsae.openfold3_aggregated_path(str(pae)) == str(agg)
    assert ipsae.resolve_input_format("auto", "cx_seed_42_sample_1_model.cif", str(pae)) == "openfold3"


def test_openfold3_chain_pair_iptm_dict():
    summary = {"chain_pair_iptm": {"(A, B)": 0.92, "(A, C)": 0.4}}
    iptm = ipsae.openfold3_chain_pair_iptm(summary, ["A", "B", "C"])
    assert iptm["A"]["B"] == iptm["B"]["A"] == 0.92
    assert iptm["C"]["A"] == 0.4 and iptm["B"]["C"] == 0.0


def test_split_structure_name_uses_real_extension():
    assert ipsae.split_structure_name("model_0.cif") == ("model_0", True)
    assert ipsae.split_structure_name("model_0.pdb") == ("model_0", False)
    assert ipsae.split_structure_name("model_0.npz") is None


def test_split_structure_name_ignores_embedded_extension():
    # rfd3 -> Boltz names carry the RFdiffusion3 backbone filename, extension and
    # all, in the middle of the design id. This must still read as a PDB.
    name = "epea_tipfix_0_model_0.cif_b0_d1_model_0.pdb"
    assert ipsae.split_structure_name(name) == (
        "epea_tipfix_0_model_0.cif_b0_d1_model_0",
        False,
    )


def test_resolve_input_format_embedded_cif_in_pdb_name():
    name = "epea_tipfix_0_model_0.cif_b0_d1_model_0.pdb"
    assert ipsae.resolve_input_format("auto", name, "whatever_pae.json") == "af2"


def _write_glyco_cif(path: Path, with_struct_conn: bool = False) -> None:
    lines = ["data_test", "#"]
    if with_struct_conn:
        lines.extend([
            "loop_",
            "_struct_conn.id",
            "_struct_conn.conn_type_id",
            "_struct_conn.ptnr1_label_asym_id",
            "_struct_conn.ptnr2_label_asym_id",
            "_struct_conn.ptnr1_label_seq_id",
            "_struct_conn.ptnr2_label_seq_id",
            "1 covale A C 1 1",
            "#",
        ])
    lines.extend([
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.label_atom_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_seq_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "ATOM 1 N ASN A 1 0.0 0.0 0.0",
        "ATOM 2 CA ASN A 1 1.0 0.0 0.0",
        "ATOM 3 CB ASN A 1 1.5 1.0 0.0",
        "ATOM 4 N ALA B 1 5.0 0.0 0.0",
        "ATOM 5 CA ALA B 1 6.0 0.0 0.0",
        "ATOM 6 CB ALA B 1 6.5 1.0 0.0",
        "HETATM 7 C1 NAG C 1 2.0 2.0 0.0",
        "HETATM 8 C3 NAG C 1 3.0 2.0 0.0",
        "HETATM 9 C10 V8P D 1 4.0 2.0 0.0",
    ])
    path.write_text("\n".join(lines) + "\n")


def test_ipsae_skips_numbered_hetatm_ligand_c1_c3_atoms(tmp_path):
    import json
    import subprocess
    import sys

    cif = tmp_path / "model.cif"
    pae = tmp_path / "confidences.json"
    _write_glyco_cif(cif, with_struct_conn=False)
    # 2 polymer residues + 3 ligand atoms = 5 tokens, 9 atoms
    pae.write_text(json.dumps({
        "atom_plddts": [90.0] * 9,
        "pae": [[1.0] * 5 for _ in range(5)],
    }))
    res = subprocess.run(
        [sys.executable, str(_MODPATH), "--format", "af3", str(pae), str(cif), "10", "10"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, res.stderr + res.stdout
    tsv = tmp_path / "model_10_10_ipsae.tsv"
    assert tsv.exists() and tsv.stat().st_size > 0


def test_ipsae_rf3_atomized_covale_residue(tmp_path):
    import json
    import subprocess
    import sys

    cif = tmp_path / "rf3_model.cif"
    pae = tmp_path / "rf3_confidences.json"
    _write_glyco_cif(cif, with_struct_conn=True)
    # ASN A:1 atomized into 3 atoms + ALA B:1 (1 token) + 3 ligand atoms = 7 tokens
    pae.write_text(json.dumps({
        "atom_plddts": [0.9] * 9,
        "pae": [[1.0] * 7 for _ in range(7)],
    }))
    res = subprocess.run(
        [sys.executable, str(_MODPATH), "--format", "rf3", str(pae), str(cif), "10", "10"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, res.stderr + res.stdout
    tsv = tmp_path / "rf3_model_10_10_ipsae.tsv"
    assert tsv.exists() and tsv.stat().st_size > 0


def test_run_ipsae2_summary_has_pair_iptm(tmp_path):
    import json

    mod_path = Path(__file__).resolve().parents[2] / "bin" / "fold" / "run_ipsae2.py"
    spec = importlib.util.spec_from_file_location("run_ipsae2", mod_path)
    run_ipsae2 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(run_ipsae2)

    keys = ("chain_pair_iptm", "pair_chains_iptm", "per_chain_pair_iptm", "iptm")
    rf3_summary = tmp_path / "rf3_summary.json"
    rf3_summary.write_text(json.dumps({"iptm": 0.3, "chain_pair_pae": [[None, 10.0], [10.0, None]]}))
    assert not run_ipsae2.summary_has_pair_iptm(rf3_summary, keys)

    af3_summary = tmp_path / "af3_summary.json"
    af3_summary.write_text(json.dumps({"iptm": 0.3, "chain_pair_iptm": [[0.5, 0.3], [0.3, 0.5]]}))
    assert run_ipsae2.summary_has_pair_iptm(af3_summary, keys)

    rf3_pae = tmp_path / "rf3_confidences.json"
    rf3_pae.write_text(json.dumps({"token_chain_ids": ["A_1", "A_1", "B_1"], "pae": [[0.0] * 3] * 3}))
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    norm_pae = run_ipsae2.normalize_rf3_pae_chain_ids(rf3_pae, ["A", "B"], out_dir)
    assert norm_pae != rf3_pae
    assert json.loads(norm_pae.read_text())["token_chain_ids"] == ["A", "A", "B"]
