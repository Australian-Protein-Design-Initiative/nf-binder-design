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
    assert "ipSAE_min" not in r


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
