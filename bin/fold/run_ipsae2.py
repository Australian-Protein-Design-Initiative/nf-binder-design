#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "numpy",
#     "pandas",
#     "scipy",
#     "gemmi",
# ]
# ///

"""Run DunbrackLab IPSAE2 on one predicted structure + PAE, with virtual target/binder groups."""

import argparse
import logging
import sys
from pathlib import Path
from typing import List, Optional

# TODO: bin/ipsae2 is a temporary vendor fallback until ipsae2 (with the multi-residue
# nonpolymer glycan patch in bin/ipsae2/ipsae/readers.py) is installed into the
# nf-binder-design-utils container alongside our PXMeter fork. Appended rather than
# prepended so a container-installed ipsae2 takes precedence once present.
_IPSAE2_DIR = Path(__file__).resolve().parent.parent / "ipsae2"
if _IPSAE2_DIR.is_dir() and str(_IPSAE2_DIR) not in sys.path:
    sys.path.append(str(_IPSAE2_DIR))

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
log = logging.getLogger(__name__)


def build_group_args(chains: List[str], binder_chain: str) -> List[str]:
    """Return --group CLI args collapsing multi-chain target/binder into virtual molecules."""
    binder_set = {c.strip() for c in str(binder_chain or "").split(",") if c.strip()}
    if not binder_set:
        return []
    binder_chains = [c for c in chains if c in binder_set]
    target_chains = [c for c in chains if c not in binder_set]
    if not binder_chains or not target_chains:
        return []
    args: List[str] = []
    if len(target_chains) > 1:
        args.extend(["--group", f"{'+'.join(target_chains)}=target"])
    if len(binder_chains) > 1:
        args.extend(["--group", f"{'+'.join(binder_chains)}=binder"])
    return args


def run_ipsae2(
    structure: Path,
    pae: Path,
    output: Path,
    summary: Optional[Path] = None,
    binder_chain: str = "",
    pae_cutoff: float = 10.0,
) -> int:
    from ipsae import cli as ipsae_cli
    from ipsae.readers import read_atoms

    atoms = read_atoms(str(structure))
    chains = list(dict.fromkeys(atoms["chain"].astype(str).tolist()))

    files = [str(structure), str(pae)]
    if summary is not None and summary.exists() and summary.stat().st_size > 0:
        if summary.resolve() != pae.resolve():
            files.append(str(summary))

    argv = (
        files
        + build_group_args(chains, binder_chain)
        + ["--all-pairs", "--pae-cutoff", str(pae_cutoff), "--output-file", str(output)]
    )
    log.info("Running ipsae2: %s", " ".join(argv))
    return int(ipsae_cli.main(argv))


def main() -> int:
    parser = argparse.ArgumentParser(description="Run IPSAE2 with virtual target/binder groups.")
    parser.add_argument("structure", type=Path, help="Predicted structure (.cif or .pdb).")
    parser.add_argument("pae", type=Path, help="PAE JSON or NPZ file.")
    parser.add_argument("--summary", type=Path, default=None, help="Optional summary confidence JSON.")
    parser.add_argument("--binder-chain", default="", help="Comma-separated binder chain IDs in structure.")
    parser.add_argument("--output", required=True, type=Path, help="Output IPSAE2 TSV path.")
    parser.add_argument("--pae-cutoff", type=float, default=10.0, help="PAE cutoff in Angstroms.")
    args = parser.parse_args()

    return run_ipsae2(
        structure=args.structure,
        pae=args.pae,
        output=args.output,
        summary=args.summary,
        binder_chain=args.binder_chain,
        pae_cutoff=args.pae_cutoff,
    )


if __name__ == "__main__":
    raise SystemExit(main())
