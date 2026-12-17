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
import json
import logging
import re
import sys
import tempfile
from pathlib import Path
from typing import Iterable, List, Optional, Sequence

# ipsae2 comes from nf-binder-design-utils:0.1.11 or later, installed from the APDI
# fork of DunbrackLab/IPSAE2. It was vendored under bin/ipsae2/ until that image
# existed; a process that runs this script must use an image that carries it.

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


def summary_has_pair_iptm(summary: Path, pair_keys: Iterable[str]) -> bool:
    """Return True if summary JSON carries a pairwise ipTM matrix/dict recognized by ipsae2."""
    try:
        data = json.loads(summary.read_text())
    except (OSError, ValueError):
        return False
    return isinstance(data, dict) and any(
        isinstance(data.get(k), (list, dict)) for k in pair_keys
    )


def normalize_rf3_pae_chain_ids(pae: Path, structure_chains: Sequence[str], tmpdir: Path) -> Path:
    """Strip RF3's trailing `_<copy>` suffix from token_chain_ids when it aligns with CIF chains."""
    if pae.suffix.lower() != ".json":
        return pae
    try:
        data = json.loads(pae.read_text())
    except (OSError, ValueError):
        return pae
    tchains = data.get("token_chain_ids") if isinstance(data, dict) else None
    if not isinstance(tchains, list) or not tchains:
        return pae
    chain_set = set(structure_chains)
    if all(str(c) in chain_set for c in tchains):
        return pae
    stripped = [re.sub(r"_\d+$", "", str(c)) for c in tchains]
    if stripped == tchains or not all(c in chain_set for c in stripped):
        return pae
    data["token_chain_ids"] = stripped
    out_pae = tmpdir / pae.name
    out_pae.write_text(json.dumps(data))
    return out_pae


def run_ipsae2(
    structure: Path,
    pae: Path,
    output: Path,
    summary: Optional[Path] = None,
    binder_chain: str = "",
    pae_cutoff: float = 10.0,
) -> int:
    from ipsae import cli as ipsae_cli
    from ipsae.native_iptm import PAIR_IPTM_KEYS
    from ipsae.readers import read_atoms

    atoms = read_atoms(str(structure))
    chains = list(dict.fromkeys(atoms["chain"].astype(str).tolist()))

    with tempfile.TemporaryDirectory(prefix="ipsae2_") as tmp:
        pae_path = normalize_rf3_pae_chain_ids(pae, chains, Path(tmp))
        files = [str(structure), str(pae_path)]
        if summary is not None and summary.exists() and summary.stat().st_size > 0:
            if summary.resolve() != pae.resolve() and summary_has_pair_iptm(summary, PAIR_IPTM_KEYS):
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
