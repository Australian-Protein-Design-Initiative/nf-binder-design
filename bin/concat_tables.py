#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# ///

"""
Stack delimited tables row-wise, taking the union of their columns.

Unlike `collectFile(keepHeader: true)` or a plain `cat`, this does not assume every input
has the same header: columns absent from an input are written empty for its rows. Tools that
build their columns from whatever a run happened to emit (rfd4-generate's
per_example_metrics.csv gains a designed_chain_path column when a design is dropped) produce
exactly that heterogeneity, and concatenating them under one header silently misaligns the
wider rows.

Values are passed through as text, so integer columns are not turned into floats by the
missing cells.
"""

import argparse
import csv
import logging
import sys
from typing import Dict, List

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
log = logging.getLogger(__name__)

# Default csv field size limit (128 kB) is small for structure-derived columns like sequences.
csv.field_size_limit(min(sys.maxsize, 2**31 - 1))


def concat(paths: List[str], sep: str = "\t") -> (List[str], List[Dict[str, str]]):
    columns: List[str] = []
    rows: List[Dict[str, str]] = []
    for path in paths:
        with open(path, newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter=sep)
            if not reader.fieldnames:
                log.warning("%s is empty, skipping", path)
                continue
            for name in reader.fieldnames:
                if name not in columns:
                    columns.append(name)
            rows.extend(reader)
    return columns, rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables", nargs="+", help="Tables to stack, in order.")
    parser.add_argument("-o", "--output", default="-", help='Output file ("-" for stdout).')
    parser.add_argument("--sep", default="\t", help="Field delimiter (default: tab).")
    parser.add_argument(
        "--sort-by",
        default=None,
        help="Optional column name to sort stacked rows by (lexicographic, stable).",
    )
    args = parser.parse_args()

    columns, rows = concat(args.tables, args.sep)
    if not columns:
        log.warning("No input table had a header; writing nothing.")
        return 0

    if args.sort_by:
        if args.sort_by in columns:
            rows.sort(key=lambda r: r.get(args.sort_by, ""))
        else:
            log.warning("--sort-by column '%s' not found; keeping input order.", args.sort_by)

    out = sys.stdout if args.output == "-" else open(args.output, "w", newline="", encoding="utf-8")
    try:
        writer = csv.DictWriter(out, fieldnames=columns, delimiter=args.sep, restval="", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    finally:
        if out is not sys.stdout:
            out.close()
    log.info("Wrote %d rows, %d columns from %d tables", len(rows), len(columns), len(args.tables))
    return 0


if __name__ == "__main__":
    sys.exit(main())
