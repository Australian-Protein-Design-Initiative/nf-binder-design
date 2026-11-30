#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = ["pytest"]
# ///

"""
A --method inverse_fold run can hold both refold modes at once: binder-mode inputs
(2 chains, one designed) go through FOLD_PULLDOWN_CORE, whole-structure-mode inputs
(monomers, all-designable, or 3+ chains) go through FOLD. Their score tables do not
share a header - only the pulldown one carries pair_id/target/binder - so
INVERSE_FOLD_FOLD_SCORES stacks them on the union of their columns before the single
REFOLD_SAMPLE_SCORES run.

This checks the join that makes that safe: bin/refold/sample_scores.py reads the
design ID from `binder` when it is set and falls back to `id`, so the empty cells
concat_tables.py writes for the whole-structure rows have to resolve to their own
`id` rather than to an empty design.

    uv run --with pytest pytest tests/bin/test_inverse_fold_mixed_mode_scores.py -q
"""

import csv
import subprocess
import sys
from pathlib import Path
from typing import Dict, List

ROOT = Path(__file__).resolve().parents[2]
CONCAT = ROOT / "bin" / "concat_tables.py"
SAMPLE_SCORES = ROOT / "bin" / "refold" / "sample_scores.py"

# One binder-mode design folded against a shared target, as FOLD_PULLDOWN_MERGE_SCORES
# emits it: `id` is the target_and_binder pair and `binder` is the design.
PULLDOWN_ROWS = [
    {
        "id": "target_and_cplx__pmpnn-soluble-48-020__1",
        "target": "target",
        "binder": "cplx__pmpnn-soluble-48-020__1",
        "tool": "boltz",
        "batch": "1",
        "model": "0",
        "iptm": "0.81",
        "plddt": "0.90",
    },
]

# One whole-structure-mode design, as FOLD_MERGE_SCORES emits it: no pair columns,
# and `id` is the design itself.
FOLD_ROWS = [
    {
        "id": "mono__pmpnn-soluble-48-020__1",
        "tool": "boltz",
        "batch": "1",
        "model": "0",
        "plddt": "0.77",
    },
]

# Both modes write their own RMSD table (COMPARE_TO_REFERENCE's rmsd.tsv and
# COMPARE_WHOLE_STRUCTURE's rmsd_whole.tsv), each keyed on the design ID rather
# than the pair ID, and both are passed to sample_scores.py as --long tables.
BINDER_RMSD_ROWS = [
    {
        "id": "cplx__pmpnn-soluble-48-020__1",
        "tool": "boltz",
        "batch": "1",
        "model": "0",
        "target_aligned_binder_dockq": "0.65",
    },
]

WHOLE_RMSD_ROWS = [
    {
        "id": "mono__pmpnn-soluble-48-020__1",
        "tool": "boltz",
        "batch": "1",
        "model": "0",
        "complex_rmsd_all": "1.90",
    },
]


def _write_tsv(path: Path, rows: List[Dict[str, str]]) -> Path:
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return path


def _read_tsv(path: Path) -> List[Dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_mixed_mode_fold_tables_stack_and_resolve_one_row_per_design(tmp_path: Path) -> None:
    pulldown = _write_tsv(tmp_path / "fold_pulldown_scores.tsv", PULLDOWN_ROWS)
    whole = _write_tsv(tmp_path / "fold_scores.tsv", FOLD_ROWS)
    stacked = tmp_path / "fold_scores_all.tsv"

    subprocess.run(
        [sys.executable, "-I", str(CONCAT), "--sort-by", "id", str(pulldown), str(whole),
         "-o", str(stacked)],
        check=True,
    )

    rows = _read_tsv(stacked)
    assert len(rows) == 2
    # The whole-structure row gains the pulldown-only columns as empty cells, which is
    # what makes `row.get("binder") or row.get("id")` fall through to its own id.
    whole_row = next(r for r in rows if r["id"] == "mono__pmpnn-soluble-48-020__1")
    assert whole_row["binder"] == ""
    assert whole_row["target"] == ""

    binder_rmsd = _write_tsv(tmp_path / "rmsd.tsv", BINDER_RMSD_ROWS)
    whole_rmsd = _write_tsv(tmp_path / "rmsd_whole.tsv", WHOLE_RMSD_ROWS)
    out = tmp_path / "refold_sample_scores.tsv"
    subprocess.run(
        [sys.executable, "-I", str(SAMPLE_SCORES), str(stacked),
         "--long", str(binder_rmsd), "--long", str(whole_rmsd),
         "-o", str(out)],
        check=True,
    )

    sample_rows = _read_tsv(out)
    assert [r["id"] for r in sample_rows] == [
        "cplx__pmpnn-soluble-48-020__1",
        "mono__pmpnn-soluble-48-020__1",
    ]

    by_id = {r["id"]: r for r in sample_rows}
    # Binder mode keeps its pair ID alongside the design ID, and picks up DockQ.
    assert by_id["cplx__pmpnn-soluble-48-020__1"]["pair_id"] == (
        "target_and_cplx__pmpnn-soluble-48-020__1"
    )
    assert by_id["cplx__pmpnn-soluble-48-020__1"]["target_aligned_binder_dockq"] == "0.65"
    # Whole-structure mode has no pair, and picks up its own whole-structure RMSD.
    assert by_id["mono__pmpnn-soluble-48-020__1"]["pair_id"] == "mono__pmpnn-soluble-48-020__1"
    assert by_id["mono__pmpnn-soluble-48-020__1"]["complex_rmsd_all"] == "1.90"
    # Neither mode's metrics leak into the other's row.
    assert by_id["mono__pmpnn-soluble-48-020__1"]["target_aligned_binder_dockq"] == ""
    assert by_id["cplx__pmpnn-soluble-48-020__1"]["complex_rmsd_all"] == ""
