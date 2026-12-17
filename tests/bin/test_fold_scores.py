#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = ["pytest", "numpy"]
# ///

"""
Unit tests for the fold.nf score-TSV pipeline:
  bin/fold/parse_fold_confidence.py  (rf3 / protenix / af2 / af2_mono -> normalized row)
  bin/fold/merge_fold_scores.py      (per-tool TSVs -> master, boltz mapped)

Run from the repo root (host python has no pytest):

    uv run --with pytest --with numpy pytest tests/bin/test_fold_scores.py -q

Fixtures are inline (the example results/ tree is gitignored), mirroring each
engine's real confidence-JSON schema. Assertions lock the normalized schema:
plddt is rescaled to 0-1, equivalent scores share a column name, and asymmetric
per-chain-pair values are dropped.
"""

import csv
import io
import json
import pickle
import subprocess
import sys
from pathlib import Path

import numpy as np

BIN = Path(__file__).resolve().parents[2] / "bin" / "fold"
CANON = [
    "tool", "id", "model", "seed", "batch", "msa_depth", "original_file", "predictions_file",
    "ranking_score", "ptm", "iptm", "plddt", "pae", "pde", "has_clash",
    "ipsae", "ipsae_d0chn", "ipsae_d0dom", "pdockq", "pdockq2", "lis",
    "iptm_binder", "ipsae2",
]


def _run(args, **kw):
    return subprocess.run([sys.executable, *args], capture_output=True, text=True, check=True, **kw)


def _rows(tsv_text):
    return list(csv.DictReader(io.StringIO(tsv_text), delimiter="\t"))


def _parse(tmp_path, tool, payload, **flags):
    j = tmp_path / "conf.json"
    j.write_text(json.dumps(payload))
    args = [str(BIN / "parse_fold_confidence.py"), "--tool", tool, "--id", "cx",
            "--model", "m0", "--original-file", "s.cif", "--predictions-file",
            f"{tool}_s.cif", "--json", str(j)]
    for k, v in flags.items():
        args += [f"--{k}", str(v)]
    return _run(args).stdout


def test_rf3_normalized(tmp_path):
    payload = {"ranking_score": 0.80, "ptm": 0.78, "iptm": 0.81,
               "overall_plddt": 0.819, "overall_pae": 9.4, "overall_pde": 2.5,
               "has_clash": False, "chain_ptm": [0.83, 0.8],
               "chain_pair_pae": [[None, 11.9], [None, None]]}
    rows = _rows(_parse(tmp_path, "rf3", payload))
    assert list(rows[0].keys()) == CANON            # exact canonical schema
    r = rows[0]
    assert r["tool"] == "rf3" and r["plddt"] == "0.819" and r["pae"] == "9.4"
    assert r["has_clash"] == "false"
    assert "chain_ptm" not in r and "chain_pair_pae" not in r   # asymmetric dropped


def test_protenix_plddt_rescaled(tmp_path):
    payload = {"ranking_score": 0.87, "ptm": 0.87, "iptm": 0.87, "plddt": 88.15,
               "gpde": 0.43, "has_clash": False,
               "chain_pair_iptm": [[0.0, 0.87], [0.87, 0.0]]}
    r = _rows(_parse(tmp_path, "protenix", payload))[0]
    assert abs(float(r["plddt"]) - 0.8815) < 1e-9   # 0-100 -> 0-1
    assert r["pde"] == "0.43" and "chain_pair_iptm" not in r


def test_af3_summary_and_full_json(tmp_path):
    payload = {"ranking_score": 0.71, "ptm": 0.66, "iptm": 0.74, "has_clash": 0.0,
               "fraction_disordered": 0.02, "chain_pair_iptm": [[0.8, 0.74], [0.74, 0.7]]}
    full = tmp_path / "full.json"
    full.write_text(json.dumps({"atom_plddts": [80.0, 90.0], "pae": [[1.0, 3.0], [5.0, 7.0]]}))
    r = _rows(_parse(tmp_path, "af3", payload, **{"full-json": full}))[0]
    assert r["tool"] == "af3" and r["iptm"] == "0.74"
    assert abs(float(r["plddt"]) - 0.85) < 1e-9     # 0-100 -> 0-1
    assert abs(float(r["pae"]) - 4.0) < 1e-9
    assert r["has_clash"] == "false"


def test_af3_without_full_json_leaves_plddt_blank(tmp_path):
    r = _rows(_parse(tmp_path, "af3", {"ranking_score": 0.5, "ptm": 0.5, "iptm": 0.4, "has_clash": 1.0}))[0]
    assert r["plddt"] == "" and r["has_clash"] == "true"


def test_openfold3_aggregated_and_full_json(tmp_path):
    payload = {"avg_plddt": 82.5, "gpde": 1.2, "iptm": 0.61, "ptm": 0.7, "disorder": 0.1,
               "has_clash": 0.0, "sample_ranking_score": 0.64,
               "chain_ptm": {"A": 0.7}, "chain_pair_iptm": {"(A, B)": 0.61}}
    full = tmp_path / "full.json"
    full.write_text(json.dumps({"plddt": [80.0, 85.0], "pde": [[0.5]], "pae": [[2.0, 4.0], [6.0, 8.0]]}))
    r = _rows(_parse(tmp_path, "openfold3", payload, **{"full-json": full}))[0]
    assert r["tool"] == "openfold3" and r["ranking_score"] == "0.64" and r["iptm"] == "0.61"
    assert abs(float(r["plddt"]) - 0.825) < 1e-9
    assert r["pde"] == "1.2" and abs(float(r["pae"]) - 5.0) < 1e-9
    assert r["has_clash"] == "false"


# ipsae.py writes one Type==min row per chain pair, in sorted pair order. On a
# three-chain target the first is A-B, a target-target interface, so the binder's
# own interface has to be asked for by name.
_IPSAE_4CHAIN = (
    "\nChn1 Chn2 PAE Dist Type ipSAE ipSAE_d0chn ipSAE_d0dom pDockQ pDockQ2 LIS\n"
    "A B 10 10 min 0.91 0.90 0.90 0.9 0.9 0.9\n"
    "A D 10 10 min 0.42 0.41 0.40 0.3 0.2 0.1\n"
    "B C 10 10 min 0.88 0.87 0.86 0.8 0.8 0.8\n"
    "C D 10 10 min 0.30 0.29 0.28 0.2 0.1 0.05\n"
)


def test_without_a_binder_chain_the_first_pair_is_kept(tmp_path):
    payload = {"ranking_score": 0.8, "ptm": 0.78, "iptm": 0.81,
               "overall_plddt": 0.8, "overall_pae": 9.4, "overall_pde": 2.5,
               "has_clash": False}
    ipsae = tmp_path / "m_10_10_ipsae.tsv"
    ipsae.write_text(_IPSAE_4CHAIN)
    r = _rows(_parse(tmp_path, "rf3", payload, **{"ipsae-tsv": ipsae}))[0]
    assert float(r["ipsae"]) == 0.91


def test_the_binder_chain_picks_its_best_interface(tmp_path):
    payload = {"ranking_score": 0.8, "ptm": 0.78, "iptm": 0.81,
               "overall_plddt": 0.8, "overall_pae": 9.4, "overall_pde": 2.5,
               "has_clash": False}
    ipsae = tmp_path / "m_10_10_ipsae.tsv"
    ipsae.write_text(_IPSAE_4CHAIN)
    r = _rows(_parse(tmp_path, "rf3", payload,
                     **{"ipsae-tsv": ipsae, "binder-chain": "D"}))[0]
    # A-D (0.42), the binder's best pair, not the target-target A-B (0.91) and not
    # the chain it barely touches (C-D, 0.30). A binder sitting on one chain of a
    # multi-chain target scores exactly 0 against the chains it does not reach.
    assert float(r["ipsae"]) == 0.42


def test_two_binder_chains_pick_the_best_pair_with_the_target(tmp_path):
    """A two-chain designed binder: chains C and D, target A and B.

    The C-D pair is internal to the binder - it says how its own chains sit against
    each other, not how it docks the target - so it must not be what ipsae reports
    even though it scores highest of the binder's pairs.
    """
    payload = {"ranking_score": 0.8, "ptm": 0.78, "iptm": 0.81,
               "overall_plddt": 0.8, "overall_pae": 9.4, "overall_pde": 2.5,
               "has_clash": False}
    ipsae = tmp_path / "m_10_10_ipsae.tsv"
    ipsae.write_text(
        "\nChn1 Chn2 PAE Dist Type ipSAE ipSAE_d0chn ipSAE_d0dom pDockQ pDockQ2 LIS\n"
        "A B 10 10 min 0.91 0.90 0.90 0.9 0.9 0.9\n"   # target-target
        "A C 10 10 min 0.42 0.41 0.40 0.3 0.2 0.1\n"   # binder chain C on target A
        "A D 10 10 min 0.10 0.09 0.08 0.1 0.1 0.1\n"
        "B C 10 10 min 0.20 0.19 0.18 0.2 0.2 0.2\n"
        "B D 10 10 min 0.30 0.29 0.28 0.2 0.1 0.05\n"
        "C D 10 10 min 0.99 0.98 0.97 0.9 0.9 0.9\n"   # binder-internal
    )
    r = _rows(_parse(tmp_path, "rf3", payload,
                     **{"ipsae-tsv": ipsae, "binder-chain": "C,D"}))[0]
    assert float(r["ipsae"]) == 0.42


def test_a_two_chain_complex_is_unchanged_by_the_binder_chain(tmp_path):
    payload = {"ranking_score": 0.8, "ptm": 0.78, "iptm": 0.81,
               "overall_plddt": 0.8, "overall_pae": 9.4, "overall_pde": 2.5,
               "has_clash": False}
    ipsae = tmp_path / "m_10_10_ipsae.tsv"
    ipsae.write_text(
        "\nChn1 Chn2 PAE Dist Type ipSAE ipSAE_d0chn ipSAE_d0dom pDockQ pDockQ2 LIS\n"
        "A B 10 10 min 0.42 0.41 0.40 0.3 0.2 0.1\n"
    )
    without = _rows(_parse(tmp_path, "rf3", payload, **{"ipsae-tsv": ipsae}))[0]
    with_binder = _rows(_parse(tmp_path, "rf3", payload,
                               **{"ipsae-tsv": ipsae, "binder-chain": "B"}))[0]
    assert without == with_binder and float(without["ipsae"]) == 0.42


def test_rf3_ipsae_tsv_merged(tmp_path):
    payload = {"ranking_score": 0.80, "ptm": 0.78, "iptm": 0.81,
               "overall_plddt": 0.819, "overall_pae": 9.4, "overall_pde": 2.5,
               "has_clash": False}
    ipsae = tmp_path / "model_10_10_ipsae.tsv"
    ipsae.write_text(
        "\nChn1 Chn2 PAE Dist Type ipSAE ipSAE_d0chn ipSAE_d0dom pDockQ pDockQ2 LIS\n"
        "A B 10 10 min 0.42 0.41 0.40 0.3 0.2 0.1\n"
    )
    r = _rows(_parse(tmp_path, "rf3", payload, **{"ipsae-tsv": ipsae}))[0]
    assert r["ipsae"] == "0.42" and r["ipsae_d0chn"] == "0.41"
    assert r["pdockq2"] == "0.2" and r["lis"] == "0.1"
    # canonical af2/rf3 table
    canon = tmp_path / "rf3_fold_scores.tsv"
    with canon.open("w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(CANON)
        w.writerow(["rf3", "cx", "seed-7_sample-0", "7", "1", "", "o.cif", "rf3_o.cif",
                    "0.8", "0.78", "0.81", "0.819", "9.4", "2.5", "false",
                    "", "", "", "", "", ""])
    # native boltz table (batch/msa_depth optional columns present here)
    # Includes BOTH lowercase ipsae_min (target-target A-B from JSON) and
    # mixed-case ipSAE_min (binder-filtered from --merge-ipsae) to verify ipSAE_min wins.
    boltz = tmp_path / "boltz_fold_scores.tsv"
    with boltz.open("w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["id", "model", "seed", "batch", "msa_depth", "original_file", "predictions_file",
                    "confidence_score", "ptm", "iptm", "complex_plddt",
                    "complex_pde", "ipsae_min", "ipSAE_min", "ipSAE_d0chn", "ipSAE_d0dom",
                    "pDockQ", "pDockQ2", "LIS", "iptm_binder", "ipsae2", "pair_chains_iptm_0_1"])
        w.writerow(["cx", "0", "43", "2", "512", "cm0.cif", "boltz_cm0.cif", "0.875", "0.82",
                    "0.88", "0.874", "0.48", "0.91", "0.63", "0.60", "0.59", "0.31", "0.22", "0.15",
                    "0.58", "0.66", "0.72"])
    out = tmp_path / "master.tsv"
    _run([str(BIN / "merge_fold_scores.py"), "--input", str(canon),
          "--input", str(boltz), "-o", str(out)])
    rows = _rows(out.read_text())
    assert [r["tool"] for r in rows] == ["boltz", "rf3"]     # sorted by tool
    b = next(r for r in rows if r["tool"] == "boltz")
    assert b["ranking_score"] == "0.875" and b["plddt"] == "0.874"
    assert b["pde"] == "0.48" and b["ipsae"] == "0.63"
    assert b["iptm_binder"] == "0.58" and b["ipsae2"] == "0.66"
    assert b["ipsae_d0chn"] == "0.60" and b["ipsae_d0dom"] == "0.59"
    assert b["pdockq"] == "0.31" and b["pdockq2"] == "0.22" and b["lis"] == "0.15"
    assert b["batch"] == "2" and b["msa_depth"] == "512"
    assert b["seed"] == "43"            # Boltz's seed survives the merge
    assert b["predictions_file"] == "boltz_cm0.cif"
    r_rf3 = next(r for r in rows if r["tool"] == "rf3")
    assert r_rf3["batch"] == "1" and r_rf3["msa_depth"] == ""
    assert r_rf3["seed"] == "7"
    assert list(rows[0].keys()) == CANON                    # master is canonical


def test_seed_column(tmp_path):
    """The seed is read off the sample label, falling back to --seed.

    Every engine but Boltz and AF2 names each sample seed-<S>_sample-<N> (rf3, af3) or
    seed_<S>_sample_<N> (openfold3, chai1, esmfold2, and protenix once
    foldNamingProtenixSeedBit has put the directory's seed back on the front). Reading
    the label rather than the job's seed is what keeps the column right for a job handed
    a whole seed list, where one job writes several seeds' samples.
    """
    payload = {"ranking_score": 0.5, "ptm": 0.5, "iptm": 0.5}

    def seed_for(model, **flags):
        j = tmp_path / "conf.json"
        j.write_text(json.dumps(payload))
        args = [str(BIN / "parse_fold_confidence.py"), "--tool", "rf3", "--id", "cx",
                "--model", model, "--json", str(j)]
        for k, v in flags.items():
            args += [f"--{k}", str(v)]
        return _rows(_run(args).stdout)[0]["seed"]

    assert seed_for("seed-42_sample-0") == "42"          # rf3 / af3
    assert seed_for("seed_7_sample_3") == "7"            # openfold3 / chai1 / esmfold2
    assert seed_for("seed_19_sample_0") == "19"          # protenix (seed from its dir)
    # The label wins over the job's seed: one job, several seeds.
    assert seed_for("seed_44_sample_0", seed="42,43,44") == "44"
    # No seed in the label (Boltz, AF2) -> the job's seed, and blank when unpinned.
    assert seed_for("0", seed="43") == "43"
    assert seed_for("0") == ""
    assert seed_for("0", seed="0") == "0"                # seed 0 is a seed
    # A design id that happens to contain "seed_N" is not a sample label: when an
    # engine's label cannot be parsed the subworkflows fall back to the file stem.
    assert seed_for("x_seed_7_binder_model", seed="42") == "42"


def test_batch_and_msa_depth_columns(tmp_path):
    payload = {"ranking_score": 0.5, "ptm": 0.5, "iptm": 0.5}
    r = _rows(_parse(tmp_path, "rf3", payload, **{"batch": "2", "msa-depth": "512"}))[0]
    assert r["batch"] == "2" and r["msa_depth"] == "512"
    # unset -> blank, not omitted (fixed column position in every row)
    r2 = _rows(_parse(tmp_path, "rf3", payload))[0]
    assert r2["batch"] == "" and r2["msa_depth"] == ""


def test_af2_mono_uses_af2_parser(tmp_path):
    pkl = tmp_path / "result_model_1.pkl"
    with pkl.open("wb") as f:
        pickle.dump({
            "ranking_confidence": 0.921,
            "ptm": 0.81,
            "plddt": np.array([90.0, 92.0]),
        }, f)
    out = _run([
        str(BIN / "parse_fold_confidence.py"),
        "--tool", "af2_mono", "--id", "cx", "--model", "1",
        "--original-file", "relaxed_model_1_ptm_pred_0.cif",
        "--predictions-file", "af2_mono_cx_run1_relaxed_model_1_ptm_pred_0.cif",
        "--pkl", str(pkl),
    ]).stdout
    r = _rows(out)[0]
    assert r["tool"] == "af2_mono"
    assert r["ranking_score"] == "0.921"
    assert r["ptm"] == "0.81"
    assert r["iptm"] == ""  # monomer_ptm pickle has no iptm
    assert abs(float(r["plddt"]) - 0.91) < 1e-9  # mean([90, 92]) / 100


def test_esmfold2_summary_and_full_json(tmp_path):
    """run_esmfold2.py writes pLDDT already on 0-1 and reports no ranking score."""
    payload = {"ptm": 0.72, "iptm": 0.64, "plddt": 0.813,
               "chain_ids": ["A", "B"], "seed": 42, "sample": 0,
               "chain_pair_iptm": [[0.0, 0.64], [0.64, 0.0]]}
    full = tmp_path / "full.json"
    full.write_text(json.dumps({"pae": [[2.0, 4.0], [6.0, 8.0]], "atom_plddts": [81.0, 82.0]}))
    r = _rows(_parse(tmp_path, "esmfold2", payload, **{"full-json": full}))[0]
    assert r["tool"] == "esmfold2" and r["ptm"] == "0.72" and r["iptm"] == "0.64"
    assert abs(float(r["plddt"]) - 0.813) < 1e-9
    assert abs(float(r["pae"]) - 5.0) < 1e-9
    assert r["ranking_score"] == "" and r["pde"] == "" and r["has_clash"] == ""


def test_esmfold2_fast_uses_esmfold2_parser_with_own_tool_tag(tmp_path):
    r = _rows(_parse(tmp_path, "esmfold2_fast", {"ptm": 0.8, "iptm": 0.5, "plddt": 0.7}))[0]
    assert r["tool"] == "esmfold2_fast" and r["iptm"] == "0.5" and r["ranking_score"] == ""


def test_esmfold2_monomer_leaves_iptm_blank(tmp_path):
    r = _rows(_parse(tmp_path, "esmfold2", {"ptm": 0.9, "iptm": None, "plddt": 0.88}))[0]
    assert r["iptm"] == "" and r["ptm"] == "0.9" and r["pae"] == ""


# --- iptm_binder ---------------------------------------------------------------
#
# Whole-complex iptm averages every inter-chain pair, so a well-packed target
# assembly carries it whatever the binder does. The numbers below are the shape a
# 6XNG refold produced: three target chains agreeing with each other at 0.86-0.92
# and a binder, chain D, with no interface at all.

SEVEN_CHAIN_IPTM = {
    "chain_ids": ["A", "B", "C", "D", "E", "F", "G"],
    "chain_pair_iptm": [
        [0.00, 0.86, 0.89, 0.02, 0.45, 0.76, 0.57],
        [0.86, 0.00, 0.92, 0.01, 0.15, 0.43, 0.26],
        [0.89, 0.92, 0.00, 0.03, 0.26, 0.35, 0.24],
        [0.02, 0.01, 0.03, 0.00, 0.00, 0.00, 0.00],
        [0.45, 0.15, 0.26, 0.00, 0.00, 0.09, 0.02],
        [0.76, 0.43, 0.35, 0.00, 0.09, 0.00, 0.04],
        [0.57, 0.26, 0.24, 0.00, 0.02, 0.04, 0.00],
    ],
    "ptm": 0.9, "iptm": 0.83, "plddt": 0.88,
}


def test_iptm_binder_is_the_binders_own_best_pair(tmp_path):
    r = _rows(_parse(tmp_path, "esmfold2", SEVEN_CHAIN_IPTM, **{"binder-chain": "D"}))[0]
    # The headline number stays the whole-complex one; the binder's is beside it.
    assert r["iptm"] == "0.83"
    assert r["iptm_binder"] == "0.03"


def test_iptm_binder_is_empty_without_a_matrix(tmp_path):
    payload = {"ptm": 0.9, "iptm": 0.83, "plddt": 0.88}
    r = _rows(_parse(tmp_path, "esmfold2", payload, **{"binder-chain": "D"}))[0]
    assert r["iptm_binder"] == ""


def test_iptm_binder_is_empty_without_a_binder_chain(tmp_path):
    r = _rows(_parse(tmp_path, "esmfold2", SEVEN_CHAIN_IPTM))[0]
    assert r["iptm_binder"] == ""


def test_iptm_binder_falls_back_to_positional_chain_ids(tmp_path):
    # AF3 writes chain_pair_iptm with no chain_ids beside it; the matrix is in input
    # chain order, which is the positional lettering every engine here assigns.
    payload = {"ptm": 0.7, "iptm": 0.74, "has_clash": 0.0,
               "chain_pair_iptm": [[0.0, 0.74], [0.74, 0.0]]}
    r = _rows(_parse(tmp_path, "af3", payload, **{"binder-chain": "B"}))[0]
    assert r["iptm_binder"] == "0.74"


def test_iptm_binder_handles_openfold3_dict_over_26_entries(tmp_path):
    # OpenFold3 writes chain_pair_iptm as a "(A, B)" dict; 8 chains give 28 pairs (>26).
    chains = ["A", "B", "C", "D", "E", "F", "G", "H"]
    pair_iptm = {}
    for i, a in enumerate(chains):
        for b in chains[i + 1:]:
            pair_iptm[f"({a}, {b})"] = 0.05
    # Target-target and binder-internal pairs are higher than the interface and must be excluded.
    pair_iptm["(A, B)"] = 0.91
    pair_iptm["(C, D)"] = 0.88
    pair_iptm["(B, D)"] = 0.73
    payload = {
        "avg_plddt": 84.0,
        "gpde": 1.1,
        "iptm": 0.61,
        "ptm": 0.70,
        "has_clash": 0.0,
        "sample_ranking_score": 0.64,
        "chain_pair_iptm": pair_iptm,
    }
    r = _rows(_parse(tmp_path, "openfold3", payload, **{"binder-chain": "C,D"}))[0]
    assert r["iptm_binder"] == "0.73"


def test_iptm_binder_deduplicates_af3_per_token_chain_ids(tmp_path):
    # AF3 summary_confidences.json emits per-token chain_ids alongside an N x N chain_pair_iptm.
    payload = {
        "ptm": 0.40,
        "iptm": 0.29,
        "has_clash": 0.0,
        "ranking_score": 0.32,
        "chain_ids": ["A"] * 5 + ["B"] * 4 + ["C"] * 3 + ["D"] * 2,
        "chain_pair_iptm": [
            [0.80, 0.85, 0.70, 0.21],
            [0.85, 0.82, 0.72, 0.64],
            [0.70, 0.72, 0.79, 0.15],
            [0.21, 0.64, 0.15, 0.75],
        ],
    }
    r = _rows(_parse(tmp_path, "af3", payload, **{"binder-chain": "D"}))[0]
    assert r["iptm_binder"] == "0.64"


def test_iptm_binder_populated_for_protenix(tmp_path):
    payload = {
        "plddt": 54.6,
        "gpde": 2.06,
        "ptm": 0.33,
        "iptm": 0.30,
        "has_clash": False,
        "ranking_score": 0.31,
        "chain_pair_iptm": [
            [0.81, 0.86, 0.69, 0.19],
            [0.86, 0.80, 0.74, 0.52],
            [0.69, 0.74, 0.78, 0.11],
            [0.19, 0.52, 0.11, 0.72],
        ],
    }
    r = _rows(_parse(tmp_path, "protenix", payload, **{"binder-chain": "D"}))[0]
    assert r["iptm_binder"] == "0.52"


def test_read_ipsae2_prefers_virtual_assembly_pair(tmp_path):
    tsv = tmp_path / "ipsae2.tsv"
    tsv.write_text(
        "chn1\tchn2\ttype1\ttype2\tmol1\tmol2\tiptm\tipsae\n"
        "A\tB\tprot\tprot\tAA_71\tAA_74\t0.85\t0.72\n"
        "A\tC\tprot\tprot\tAA_71\tAA_43\t0.20\t0.31\n"
        "A+B\tC+D\tgroup\tgroup\ttarget\tbinder\tNA\t0.284\n"
        "C\tD\tprot\tprot\tAA_43\tAA_46\t0.80\t0.79\n"
    )
    payload = {"ptm": 0.7, "iptm": 0.5, "plddt": 0.8}
    r = _rows(_parse(tmp_path, "esmfold2", payload, **{"binder-chain": "C,D", "ipsae2-tsv": str(tsv)}))[0]
    assert r["ipsae2"] == "0.284"


def test_read_ipsae2_handles_two_chain_and_na(tmp_path):
    tsv = tmp_path / "ipsae2_two.tsv"
    tsv.write_text(
        "chn1\tchn2\ttype1\ttype2\tmol1\tmol2\tiptm\tipsae\n"
        "A\tB\tprot\tprot\tAA_100\tAA_60\t0.62\t0.415\n"
    )
    payload = {"ptm": 0.7, "iptm": 0.62, "plddt": 0.8}
    r = _rows(_parse(tmp_path, "esmfold2", payload, **{"binder-chain": "B", "ipsae2-tsv": str(tsv)}))[0]
    assert r["ipsae2"] == "0.415"

    tsv_na = tmp_path / "ipsae2_na.tsv"
    tsv_na.write_text(
        "chn1\tchn2\ttype1\ttype2\tmol1\tmol2\tiptm\tipsae\n"
        "A\tB\tprot\tprot\tAA_100\tAA_60\t0.10\tNA\n"
    )
    r_na = _rows(_parse(tmp_path, "esmfold2", payload, **{"binder-chain": "B", "ipsae2-tsv": str(tsv_na)}))[0]
    assert r_na["ipsae2"] == ""


def test_run_ipsae2_build_group_args():
    if str(BIN) not in sys.path:
        sys.path.insert(0, str(BIN))
    from run_ipsae2 import build_group_args

    assert build_group_args(["A", "B", "C", "D"], "C,D") == ["--group", "A+B=target", "--group", "C+D=binder"]
    assert build_group_args(["A", "B", "C", "D"], "D") == ["--group", "A+B+C=target"]
    assert build_group_args(["A", "B"], "B") == []
