#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = ["pytest"]
# ///

"""
Tests for bin/concat_tables.py.

    uv run --with pytest pytest tests/bin/test_concat_tables.py -q

The case that matters is heterogeneous headers: rfd4-generate emits an extra
designed_chain_path column for batches where a design was dropped, and stacking those under
a narrower header silently misaligns every value in the wider rows.
"""

import csv
import importlib.util
from pathlib import Path

_MODPATH = Path(__file__).resolve().parents[2] / "bin" / "concat_tables.py"
_spec = importlib.util.spec_from_file_location("concat_tables", _MODPATH)
concat_tables = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(concat_tables)


def _write(path: Path, rows: str) -> str:
    path.write_text(rows)
    return str(path)


def test_union_of_columns_keeps_values_aligned(tmp_path):
    narrow = _write(tmp_path / "a.tsv", "id\tplddt\n1\t0.9\n")
    wide = _write(tmp_path / "b.tsv", "id\tplddt\tdesigned_chain_path\n2\t0.8\tB.cif\n")

    columns, rows = concat_tables.concat([narrow, wide])

    assert columns == ["id", "plddt", "designed_chain_path"]
    # Rows keep only the keys their own file had; DictWriter(restval="") fills the rest.
    assert rows[0] == {"id": "1", "plddt": "0.9"}
    assert rows[1] == {"id": "2", "plddt": "0.8", "designed_chain_path": "B.cif"}


def test_missing_cells_are_written_empty(tmp_path):
    narrow = _write(tmp_path / "a.tsv", "id\tplddt\n1\t0.9\n")
    wide = _write(tmp_path / "b.tsv", "id\tplddt\textra\n2\t0.8\tx\n")
    out = tmp_path / "out.tsv"

    columns, rows = concat_tables.concat([narrow, wide])
    with open(out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", restval="", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    assert out.read_text() == "id\tplddt\textra\n1\t0.9\t\n2\t0.8\tx\n"


def test_empty_table_is_skipped(tmp_path):
    empty = _write(tmp_path / "empty.tsv", "")
    good = _write(tmp_path / "good.tsv", "id\n1\n")

    columns, rows = concat_tables.concat([empty, good])

    assert columns == ["id"]
    assert len(rows) == 1
