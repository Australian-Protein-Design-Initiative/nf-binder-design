#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = [
#     "biopython",
# ]
# ///

"""Expand PDB chain IDs into ProteinMPNN --designable_res residue ranges."""

from __future__ import annotations

import argparse
import gzip
import logging
import sys
from typing import Dict, List, Optional, Tuple

from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa

logging.basicConfig(
    level=logging.INFO,
    format="%(levelname)s: %(message)s",
    stream=sys.stderr,
)
logger = logging.getLogger(__name__)


def _read_chain_residues(pdb_path: str) -> Dict[str, List[Tuple[int, str]]]:
    """Return {chain_id: [(resseq, icode), ...]} for protein residues in model 0."""
    parser = PDBParser(QUIET=True)
    if pdb_path.lower().endswith(".gz"):
        with gzip.open(pdb_path, "rt", encoding="utf-8") as handle:
            structure = parser.get_structure("structure", handle)
    else:
        structure = parser.get_structure("structure", pdb_path)

    models = list(structure.get_models())
    if not models:
        return {}

    chains: Dict[str, List[Tuple[int, str]]] = {}
    for chain in models[0].get_chains():
        chain_id = chain.id.strip()
        if not chain_id:
            continue
        residues: List[Tuple[int, str]] = []
        for residue in chain:
            hetflag, resseq, icode = residue.id
            if hetflag != " ":
                continue
            if not is_aa(residue, standard=False):
                continue
            residues.append((int(resseq), (icode or "").strip()))
        if residues:
            chains[chain_id] = residues
    return chains


def _format_chain_ranges(chain_id: str, residues: List[Tuple[int, str]]) -> List[str]:
    """Collapse contiguous positive integer residues into inclusive ranges.

    Kuhlman-Lab/proteinmpnn's generate_json.py splits residue tokens on (\\d+) and
    requires exactly (chain, positive_int), so insertion codes (e.g. H52A) and
    negative residue numbers cannot be represented and must be rejected cleanly.
    """
    bad_icodes = [f"{chain_id}{r}{ic}" for r, ic in residues if ic]
    if bad_icodes:
        sample = ", ".join(bad_icodes[:5])
        raise ValueError(
            f"Chain '{chain_id}' contains PDB insertion codes ({sample}), which "
            "Kuhlman-Lab/proteinmpnn's generate_json.py cannot parse. Renumber the "
            "PDB with sequential positive integers first."
        )
    bad_neg = [f"{chain_id}{r}" for r, _ic in residues if r < 0]
    if bad_neg:
        sample = ", ".join(bad_neg[:5])
        raise ValueError(
            f"Chain '{chain_id}' contains negative residue numbers ({sample}), which "
            "Kuhlman-Lab/proteinmpnn's generate_json.py cannot parse. Renumber the "
            "PDB with positive residue numbers first."
        )

    tokens: List[str] = []
    run_start: Optional[int] = None
    run_end: Optional[int] = None

    def flush() -> None:
        nonlocal run_start, run_end
        if run_start is None:
            return
        if run_start == run_end:
            tokens.append(f"{chain_id}{run_start}")
        else:
            tokens.append(f"{chain_id}{run_start}-{chain_id}{run_end}")
        run_start = None
        run_end = None

    for resseq, _icode in residues:
        if run_start is None:
            run_start = resseq
            run_end = resseq
        elif resseq == run_end + 1:
            run_end = resseq
        else:
            flush()
            run_start = resseq
            run_end = resseq

    flush()
    return tokens


def build_designable_res(pdb_path: str, requested_chains: List[str]) -> str:
    chains = _read_chain_residues(pdb_path)
    if not chains:
        raise ValueError(f"No protein chains found in '{pdb_path}'.")

    missing = [c for c in requested_chains if c not in chains]
    if missing:
        available = ", ".join(sorted(chains.keys()))
        raise ValueError(
            f"Requested design chain(s) {', '.join(missing)} not found in '{pdb_path}' "
            f"(available protein chains: {available})."
        )

    tokens: List[str] = []
    for chain_id in requested_chains:
        tokens.extend(_format_chain_ranges(chain_id, chains[chain_id]))
    return ",".join(tokens)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Expand PDB chain IDs into ProteinMPNN --designable_res ranges."
    )
    parser.add_argument("pdb", help="Input PDB file (.pdb or .pdb.gz).")
    parser.add_argument(
        "--chains",
        required=True,
        help="Comma-separated chain IDs to expand (e.g. 'B' or 'A,B').",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="-",
        help='Output file path, or "-" for stdout (default: "-").',
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    requested = [c.strip() for c in args.chains.split(",") if c.strip()]
    if not requested:
        logger.error("--chains must name at least one chain ID.")
        return 1

    try:
        result = build_designable_res(args.pdb, requested)
    except (OSError, ValueError) as exc:
        logger.error("%s", exc)
        return 1

    if args.output == "-":
        sys.stdout.write(result + "\n")
    else:
        with open(args.output, "w", encoding="utf-8") as handle:
            handle.write(result + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
