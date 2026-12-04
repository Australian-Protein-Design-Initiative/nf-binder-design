#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = ["pytest", "pandas"]
# ///

"""
Tests for bin/rfd3/tsv_to_binders_fasta.py.

    uv run --with pytest --with pandas pytest tests/bin/test_tsv_to_binders_fasta.py -q

The case that matters is a missing score value: designs that were not refolded (filtered
out by --refold_filter/--refold_max) have empty refold columns, and on pandas >= 3 the old
`astype(str)` concatenation turned those whole headers into NaN.
"""

import importlib.util
import sys
from pathlib import Path

_MODPATH = Path(__file__).resolve().parents[2] / "bin" / "rfd3" / "tsv_to_binders_fasta.py"
_spec = importlib.util.spec_from_file_location("tsv_to_binders_fasta", _MODPATH)
tsv_to_binders_fasta = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(tsv_to_binders_fasta)


def _run(tmp_path: Path, tsv_text: str, scores: str) -> str:
    tsv = tmp_path / "combined_scores.tsv"
    tsv.write_text(tsv_text)
    out = tmp_path / "binders.fasta"
    sys.argv = ["tsv_to_binders_fasta.py", str(tsv), "--scores", scores, "-o", str(out)]
    assert tsv_to_binders_fasta.main() == 0
    return out.read_text()


def test_missing_score_still_writes_header(tmp_path):
    fasta = _run(
        tmp_path,
        "id\tsequence\tconsensus_z\n"
        "design_0\tPEPTIDE\t1.5\n"
        "design_1\tSEQWENCE\t\n",
        "consensus_z",
    )
    assert fasta == (
        ">design_0|consensus_z=1.5\nPEPTIDE\n"
        ">design_1|consensus_z=NA\nSEQWENCE\n"
    )
