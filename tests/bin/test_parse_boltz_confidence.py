#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = ["pytest", "pandas"]
# ///

"""
Unit tests for bin/parse_boltz_confidence.py (shared between fold.nf's
FOLD_PARSE_BOLTZ_CONFIDENCE and the Boltz refold comparison modules).

    uv run --with pytest --with pandas pytest tests/bin/test_parse_boltz_confidence.py -q
"""

import csv
import io
import json
import subprocess
import sys
from pathlib import Path

import pytest

BIN = Path(__file__).resolve().parents[2] / "bin"


def _run(args):
    return subprocess.run([sys.executable, str(BIN / "parse_boltz_confidence.py"), *args],
                           capture_output=True, text=True, check=True)


def _rows(tsv_text):
    return list(csv.DictReader(io.StringIO(tsv_text), delimiter="\t"))


def test_batch_and_msa_depth_columns(tmp_path):
    j = tmp_path / "conf.json"
    j.write_text(json.dumps({"confidence_score": 0.9, "ptm": 0.8}))
    out = _run(["--json", str(j), "--id", "cx", "--model", "0",
                "--batch", "2", "--msa-depth", "512"]).stdout
    r = _rows(out)[0]
    assert r["batch"] == "2" and r["msa_depth"] == "512"
    assert list(r.keys()).index("batch") == list(r.keys()).index("model") + 1


def test_seed_column(tmp_path):
    """Boltz names nothing after the seed, so the score table is its only record."""
    j = tmp_path / "conf.json"
    j.write_text(json.dumps({"confidence_score": 0.9, "ptm": 0.8}))
    out = _run(["--json", str(j), "--id", "cx", "--model", "0",
                "--seed", "43", "--batch", "2"]).stdout
    r = _rows(out)[0]
    assert r["seed"] == "43"
    assert list(r.keys()).index("seed") == list(r.keys()).index("model") + 1
    # Unpinned (--boltz_seed false) passes an empty string: the column stays, blank, so
    # every row of a run has the same shape.
    r2 = _rows(_run(["--json", str(j), "--id", "cx", "--model", "0", "--seed", ""]).stdout)[0]
    assert r2["seed"] == ""
    # Omitted entirely by the non-fold callers that share this script.
    r3 = _rows(_run(["--json", str(j), "--id", "cx", "--model", "0"]).stdout)[0]
    assert "seed" not in r3


def test_batch_and_msa_depth_omitted_when_unset(tmp_path):
    j = tmp_path / "conf.json"
    j.write_text(json.dumps({"confidence_score": 0.9}))
    out = _run(["--json", str(j), "--id", "cx", "--model", "0"]).stdout
    r = _rows(out)[0]
    assert "batch" not in r and "msa_depth" not in r


def test_merge_ipsae_fills_min_row_columns(tmp_path):
    j = tmp_path / "conf.json"
    j.write_text(json.dumps({"confidence_score": 0.9, "ptm": 0.8}))
    ipsae = tmp_path / "model_10_10_ipsae.tsv"
    ipsae.write_text(
        "Chn1\tChn2\tPAE\tDist\tType\tipSAE\tipSAE_d0chn\tipSAE_d0dom\tipTM_af\tipTM_d0chn"
        "\tpDockQ\tpDockQ2\tLIS\tn0res\tn0chn\tn0dom\td0res\td0chn\td0dom"
        "\tnres1\tnres2\tdist1\tdist2\tModel\n"
        "A\tB\t10\t10\tmin\t0.42\t0.41\t0.40\t0.5\t0.5\t0.3\t0.2\t0.1"
        "\t10\t10\t10\t5\t5\t5\t10\t10\t5\t5\tmodel\n"
    )
    out = _run(["--json", str(j), "--id", "cx", "--merge-ipsae", str(ipsae)]).stdout
    r = _rows(out)[0]
    assert r["ipSAE_min"] == "0.42"
    assert r["ipSAE_d0chn"] == "0.41" and r["ipSAE_d0dom"] == "0.4"
    assert r["pDockQ"] == "0.3" and r["pDockQ2"] == "0.2" and r["LIS"] == "0.1"


def test_merge_ipsae_no_min_row_is_harmless(tmp_path):
    j = tmp_path / "conf.json"
    j.write_text(json.dumps({"confidence_score": 0.9}))
    ipsae = tmp_path / "empty_ipsae.tsv"
    ipsae.write_text(
        "Chn1\tChn2\tPAE\tDist\tType\tipSAE\tipSAE_d0chn\tipSAE_d0dom\tipTM_af\tipTM_d0chn"
        "\tpDockQ\tpDockQ2\tLIS\tn0res\tn0chn\tn0dom\td0res\td0chn\td0dom"
        "\tnres1\tnres2\tdist1\tdist2\tModel\n"
    )
    out = _run(["--json", str(j), "--id", "cx", "--merge-ipsae", str(ipsae)]).stdout
    r = _rows(out)[0]
    assert r["ipSAE_min"] == ""


if __name__ == "__main__":
    import pytest
    raise SystemExit(pytest.main([__file__, "-q"]))


_IPSAE_HEADER = (
    "Chn1\tChn2\tPAE\tDist\tType\tipSAE\tipSAE_d0chn\tipSAE_d0dom\tipTM_af\tipTM_d0chn"
    "\tpDockQ\tpDockQ2\tLIS\tn0res\tn0chn\tn0dom\td0res\td0chn\td0dom"
    "\tnres1\tnres2\tdist1\tdist2\tModel\n"
)


def _ipsae_min_row(chn1: str, chn2: str, ipsae: str) -> str:
    return (
        f"{chn1}\t{chn2}\t10\t10\tmin\t{ipsae}\t0.41\t0.40\t0.5\t0.5\t0.3\t0.2\t0.1"
        "\t10\t10\t10\t5\t5\t5\t10\t10\t5\t5\tmodel\n"
    )


def test_the_binder_chain_picks_its_best_interface(tmp_path):
    # Four chains: A, B, C target and D binder. ipsae.py writes one min row per
    # pair in sorted order, so the first is the A-B target-target interface.
    j = tmp_path / "conf.json"
    j.write_text(json.dumps({"confidence_score": 0.9, "ptm": 0.8}))
    ipsae = tmp_path / "model_10_10_ipsae.tsv"
    ipsae.write_text(
        _IPSAE_HEADER
        + _ipsae_min_row("A", "B", "0.91")
        + _ipsae_min_row("A", "D", "0.42")
        + _ipsae_min_row("C", "D", "0.30")
    )
    out = _run(["--json", str(j), "--id", "cx", "--model", "0",
                "--merge-ipsae", str(ipsae), "--binder-chain", "D"]).stdout
    assert float(_rows(out)[0]["ipSAE_min"]) == 0.42

    # Without it, the first pair is kept - which is what every two-chain run got.
    out = _run(["--json", str(j), "--id", "cx", "--model", "0",
                "--merge-ipsae", str(ipsae)]).stdout
    assert float(_rows(out)[0]["ipSAE_min"]) == 0.91


def test_multichain_binder_excludes_internal_pair_and_extracts_iptm_binder_and_ipsae2(tmp_path):
    j = tmp_path / "conf.json"
    j.write_text(json.dumps({
        "confidence_score": 0.9,
        "ptm": 0.8,
        "iptm": 0.85,
        "pair_chains_iptm": {
            "0": {"0": 0.95, "1": 0.92, "2": 0.51, "3": 0.30},
            "1": {"0": 0.91, "1": 0.94, "2": 0.20, "3": 0.44},
            "2": {"0": 0.50, "1": 0.21, "2": 0.90, "3": 0.88},
            "3": {"0": 0.29, "1": 0.45, "2": 0.89, "3": 0.91},
        },
    }))
    ipsae = tmp_path / "model_10_10_ipsae.tsv"
    ipsae.write_text(
        _IPSAE_HEADER
        + _ipsae_min_row("A", "B", "0.95")  # target-target
        + _ipsae_min_row("A", "C", "0.52")  # binder-target best
        + _ipsae_min_row("B", "D", "0.31")  # binder-target
        + _ipsae_min_row("C", "D", "0.99")  # binder-internal
    )
    ipsae2 = tmp_path / "ipsae2.tsv"
    ipsae2.write_text(
        "chn1\tchn2\tmol1\tmol2\tipsae\n"
        "A\tB\tprotein\tprotein\t0.93\n"
        "A+B\tC+D\ttarget\tbinder\t0.61\n"
    )
    out = _run([
        "--json", str(j), "--id", "cx", "--model", "0",
        "--merge-ipsae", str(ipsae),
        "--ipsae2-tsv", str(ipsae2),
        "--binder-chain", "C,D",
    ]).stdout
    row = _rows(out)[0]
    assert float(row["ipSAE_min"]) == pytest.approx(0.52)
    assert float(row["iptm_binder"]) == pytest.approx(0.51)
    assert float(row["ipsae2"]) == pytest.approx(0.61)


def test_missing_binder_chain_does_not_fall_back_to_target_target_pair(tmp_path):
    j = tmp_path / "conf.json"
    j.write_text(json.dumps({"confidence_score": 0.9, "ptm": 0.8}))
    ipsae = tmp_path / "model_10_10_ipsae.tsv"
    ipsae.write_text(_IPSAE_HEADER + _ipsae_min_row("A", "B", "0.91"))
    out = _run([
        "--json", str(j), "--id", "cx", "--model", "0",
        "--merge-ipsae", str(ipsae), "--binder-chain", "Z",
    ]).stdout
    row = _rows(out)[0]
    assert "ipSAE_min" not in row or row["ipSAE_min"] == ""


def test_legacy_json_ipsae_min_not_reintroduced_after_merge_fold_scores(tmp_path):
    j = tmp_path / "confidence.json"
    j.write_text(json.dumps({"confidence_score": 0.8, "ipsae_min": 0.91}))
    pairs = tmp_path / "pairs.tsv"
    pairs.write_text("Chn1\tChn2\tType\tipSAE\nA\tB\tmin\t0.91\n")
    scores_tsv = tmp_path / "scores.tsv"
    out = _run([
        "--id", "example", "--binder-chain", "C",
        "--json", str(j), "--merge-ipsae", str(pairs),
    ]).stdout
    scores_tsv.write_text(out)
    merged = subprocess.run(
        [sys.executable, str(BIN / "fold" / "merge_fold_scores.py"), "--input", str(scores_tsv)],
        capture_output=True, text=True, check=True,
    ).stdout
    row = _rows(merged)[0]
    assert row["ipsae"] == ""


def test_fixed_column_alignment_across_mixed_chain_counts_and_missing_ipsae2(tmp_path):
    import numpy as np

    j1 = tmp_path / "c1.json"
    j1.write_text(json.dumps({
        "confidence_score": 0.8,
        "pair_chains_iptm": {"0": {"0": 0.9, "1": 0.5}, "1": {"0": 0.5, "1": 0.9}},
    }))
    j2 = tmp_path / "c2.json"
    j2.write_text(json.dumps({
        "confidence_score": 0.7,
        "pair_chains_iptm": {
            "0": {"0": 0.9, "1": 0.8, "2": 0.4},
            "1": {"0": 0.8, "1": 0.9, "2": 0.3},
            "2": {"0": 0.4, "1": 0.3, "2": 0.9},
        },
    }))
    pae = tmp_path / "pae.npz"
    np.savez(pae, pae=np.array([[1.0, 4.0], [4.0, 1.0]]))
    ipsae2 = tmp_path / "ipsae2.tsv"
    ipsae2.write_text("chn1\tchn2\tmol1\tmol2\tipsae\nA\tB\tprot\tprot\t0.65\n")

    t1 = _run(["--id", "d1", "--model", "0", "--json", str(j1), "--binder-chain", "B", "--ipsae2-tsv", str(ipsae2), "--pae-npz", str(pae)]).stdout
    t2 = _run(["--id", "d2", "--model", "0", "--json", str(j2), "--binder-chain", "C", "--pae-npz", str(pae)]).stdout

    # Simulate Nextflow collectFile(keepHeader: true, skip: 1) in both row orders.
    h1, r1 = t1.splitlines()[0], t1.splitlines()[1]
    h2, r2 = t2.splitlines()[0], t2.splitlines()[1]
    assert h1 == h2
    for combined in (f"{h1}\n{r1}\n{r2}\n", f"{h2}\n{r2}\n{r1}\n"):
        rows = {r["id"]: r for r in _rows(combined)}
        assert float(rows["d1"]["ipsae2"]) == pytest.approx(0.65)
        assert rows["d2"]["ipsae2"] == ""
        assert float(rows["d2"]["pae"]) == pytest.approx(2.5)
