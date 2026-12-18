#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = ["biopython"]
# ///

"""List unique chain IDs (all or polymers-only) from a structure file."""

from __future__ import annotations

import argparse
import gzip
import logging
import re
import subprocess
import sys
from pathlib import Path

from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Polypeptide import is_aa

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
log = logging.getLogger(__name__)

_NUCLEIC_RESNAMES = frozenset({"DA", "DC", "DG", "DT", "DU", "A", "C", "G", "U", "I"})


def _is_polymer_chain(chain) -> bool:
    for res in chain:
        rname = res.get_resname().strip().upper()
        if is_aa(rname, standard=False) or rname in _NUCLEIC_RESNAMES:
            return True
    return False


def _parse_contig_chain_order(contigs: str) -> list[str]:
    """Extract unique chain IDs from an RFD3 contig string in appearance order."""
    seen: list[str] = []
    for m in re.finditer(r"(?:^|[\s,/\[\]'\"])([A-Za-z])\d+", contigs):
        cid = m.group(1)
        if cid not in seen:
            seen.append(cid)
    return seen


def _list_chains_biopython(structure: Path, polymers_only: bool) -> list[str]:
    lower = structure.name.lower()
    is_cif = lower.endswith((".cif", ".cif.gz", ".mmcif", ".mmcif.gz"))
    parser = MMCIFParser(QUIET=True) if is_cif else PDBParser(QUIET=True)
    opener = gzip.open if lower.endswith(".gz") else open
    with opener(structure, "rt") as fh:
        st = parser.get_structure("s", fh)
    if len(st) == 0:
        return []
    chains: list[str] = []
    for ch in st[0]:
        if polymers_only and not _is_polymer_chain(ch):
            continue
        if ch.id not in chains:
            chains.append(ch.id)
    return chains


def gemmi_list_chains(
    structure: Path,
    polymers_only: bool = False,
    contigs: str = "",
) -> list[str]:
    """Return chain IDs in *structure*.

    Default (no flags): sorted unique chain IDs via ``gemmi residues -c -s -s -s``.
    With ``--polymers-only`` or ``--contigs``: inspects residue chemistry with
    Biopython so ligand-only chains (e.g. ZN on chain A) are excluded when
    requested and polymer chains are ordered by appearance in *contigs*
    (falling back to file order).
    """
    if polymers_only or contigs.strip():
        chains = _list_chains_biopython(structure, polymers_only=polymers_only)
        contig_order = _parse_contig_chain_order(contigs) if contigs.strip() else []
        if contig_order:
            chain_set = set(chains)
            ordered = [c for c in contig_order if c in chain_set]
            ordered_set = set(ordered)
            ordered.extend(c for c in chains if c not in ordered_set)
            return ordered
        return chains

    cmd = ["gemmi", "residues", "-c", "-s", "-s", "-s", str(structure)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        log.error("Command failed: %s\n%s", " ".join(cmd), r.stderr.strip())
        sys.exit(1)
    lines = r.stdout.splitlines()
    if len(lines) < 2:
        return []
    chains_set: set[str] = set()
    for line in lines[1:]:
        parts = line.split()
        if parts:
            chains_set.add(parts[0])
    return sorted(chains_set)


def main() -> int:
    p = argparse.ArgumentParser(description="Print unique chain IDs from a structure file (one per line).")
    p.add_argument("structure", type=Path, help="PDB or mmCIF input")
    p.add_argument(
        "--polymers-only",
        action="store_true",
        help="Exclude non-polymer (ligand/ion/solvent-only) chains",
    )
    p.add_argument(
        "--contigs",
        default="",
        help="Optional RFD3 contig string; orders matching chains by first appearance",
    )
    args = p.parse_args()
    for ch in gemmi_list_chains(
        args.structure,
        polymers_only=args.polymers_only,
        contigs=args.contigs,
    ):
        print(ch)
    return 0


if __name__ == "__main__":
    sys.exit(main())
