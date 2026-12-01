#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = ["biopython"]
# ///

"""Convert RFD4-Proteina inverse-folding designs into fold-ready FASTAs, manifest, and scores TSV.

`rfd4-generate generation=inverse_folding` returns each design as a CIF with the
input backbone unchanged and a resampled sequence, so the sequences are read back
out of those structures rather than from a FASTA.
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence

_BIN = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_BIN / "inverse_fold"))
sys.path.insert(0, str(_BIN))
from fold_inputs import FoldInputs  # noqa: E402  (imports follow the sys.path inserts)
from pdb_to_fasta import get_chain_sequences  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
logger = logging.getLogger(__name__)

RFD4_COLUMNS = ["rfd4_design_cif"]

STRUCTURE_GLOBS = ("*.cif", "*.cif.gz", "*.pdb", "*.pdb.gz")


def collect_designs(inputs: Sequence[str]) -> List[Path]:
    """Expand directory arguments into a sorted list of design structures."""
    paths: List[Path] = []
    for item in inputs:
        p = Path(item)
        if p.is_dir():
            for pattern in STRUCTURE_GLOBS:
                paths.extend(sorted(p.glob(pattern)))
        elif p.is_file():
            paths.append(p)
    # Sorted by name so design indices are stable across -resume and across hosts.
    return sorted(set(paths), key=lambda q: q.name)


def chain_sequences(path: Path) -> Dict[str, str]:
    """Per-chain one-letter sequences, in the order the chains appear.

    `.cif.zst` is not handled: rfd4-generate only writes it with
    `compress_outputs=true`, which this workflow does not set.
    """
    if path.name.endswith(".zst"):
        raise ValueError(
            f"'{path.name}' is zstd-compressed; rerun without compress_outputs=true."
        )
    return get_chain_sequences(str(path))


def parse_chain_list(raw: Optional[str]) -> List[str]:
    if not raw:
        return []
    s = raw.strip()
    if not s or s.lower() == "false":
        return []
    return [c.strip() for c in s.split(",") if c.strip()]


def convert(
    design_paths: Sequence[Path],
    native_path: Path,
    source_structure: str,
    engine: str,
    code: str,
    variant: str,
    checkpoint: str,
    design_chains: Optional[str],
    complex_out_dir: Path,
    binder_out_dir: Path,
    target_fasta_out: Optional[Path],
    manifest_out: Path,
    scores_out: Path,
    combined_fasta_out: Optional[Path] = None,
    binder_chain_override: Optional[str] = None,
    target_chain_override: Optional[str] = None,
    target_id: str = "target",
    include_native: bool = False,
) -> Dict[str, object]:
    native_seqs = chain_sequences(native_path)
    if not native_seqs:
        raise ValueError(f"No protein chains found in input structure '{native_path}'.")
    chain_ids = list(native_seqs)
    native_parts = [native_seqs[c] for c in chain_ids]

    requested = parse_chain_list(design_chains)
    missing = [c for c in requested if c not in chain_ids]
    if missing:
        raise ValueError(
            f"--rfd4if_design_chains '{','.join(missing)}' not present in '{native_path}' "
            f"chains ({', '.join(chain_ids)})."
        )
    designable_chains = requested or list(chain_ids)
    fixed_chains = [c for c in chain_ids if c not in designable_chains]

    if not design_paths:
        raise ValueError("RFD4-Proteina produced no design structures to convert.")

    builder = FoldInputs(
        source_structure=source_structure,
        chain_ids=chain_ids,
        designable_chains=designable_chains,
        engine=engine,
        variant=variant,
        checkpoint=checkpoint,
        complex_out_dir=complex_out_dir,
        binder_out_dir=binder_out_dir,
        binder_chain_override=binder_chain_override,
        target_chain_override=target_chain_override,
    )

    if include_native:
        builder.add(
            design_id=f"{builder.san_struct}__native",
            parts=native_parts,
            sample="native",
            is_native=True,
        )

    identical_to_native = 0
    for ix, path in enumerate(design_paths, start=1):
        seqs = chain_sequences(path)
        if list(seqs) != chain_ids:
            raise ValueError(
                f"Design '{path.name}' has chains ({', '.join(seqs) or 'none'}) but the input "
                f"structure has ({', '.join(chain_ids)}). RFD4-Proteina renamed or dropped a "
                "chain, so its sequences cannot be matched back to the input."
            )
        parts = [seqs[c] for c in chain_ids]

        # C_SEQ is a model condition, not a hard constraint, and the upstream docs do not
        # state that it is honoured under generation=inverse_folding. A fixed chain whose
        # sequence came back changed would silently invalidate every downstream RMSD and
        # DockQ comparison against the input, so it fails the task instead.
        for cid in fixed_chains:
            if seqs[cid] != native_seqs[cid]:
                raise ValueError(
                    f"Design '{path.name}' changed chain {cid}, which was held fixed "
                    f"(designed chains: {', '.join(designable_chains)}). The C_SEQ condition "
                    "did not hold. Redesign every chain instead, or report this upstream."
                )

        if parts == native_parts:
            identical_to_native += 1

        builder.add(
            design_id=f"{builder.san_struct}__{code}-{variant}__{ix}",
            parts=parts,
            sample=str(ix),
            extra={"rfd4_design_cif": path.name},
        )

    if identical_to_native == len(design_paths):
        logger.warning(
            "All %d designed sequence(s) for '%s' (%s) are identical to native.",
            len(design_paths),
            builder.san_struct,
            variant,
        )

    return builder.write(
        manifest_out=manifest_out,
        scores_out=scores_out,
        extra_columns=RFD4_COLUMNS,
        native_parts=native_parts,
        target_fasta_out=target_fasta_out,
        target_id=target_id,
        combined_fasta_out=combined_fasta_out,
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument(
        "designs", nargs="+", help="Design CIF/PDB files, or directories holding them."
    )
    parser.add_argument(
        "--native", required=True, type=Path, help="Input structure the designs were folded onto."
    )
    parser.add_argument("--source-structure", required=True, help="Input structure ID.")
    parser.add_argument("--engine", default="rfd4_proteina", help="Engine name.")
    parser.add_argument("--code", default="rfd4", help="Engine short code.")
    parser.add_argument("--variant", required=True, help="Variant label.")
    parser.add_argument("--checkpoint", default="", help="Checkpoint path/name.")
    parser.add_argument(
        "--design-chains", default="", help="Chains that were redesigned; empty means all."
    )
    parser.add_argument("--binder-chain", default="", help="Optional --refold_binder_chain override.")
    parser.add_argument("--target-chain", default="", help="Optional --refold_target_chain override.")
    parser.add_argument("--target-id", default="target", help="Target FASTA header ID.")
    parser.add_argument(
        "--include-native",
        action="store_true",
        help="Emit the native sequence record as <structure>__native.",
    )
    parser.add_argument("--complex-out-dir", type=Path, default=Path("fold_inputs/complex"))
    parser.add_argument("--binder-out-dir", type=Path, default=Path("fold_inputs/binders"))
    parser.add_argument("--target-fasta-out", type=Path, default=Path("target.fasta"))
    parser.add_argument("--manifest-out", type=Path, default=Path("manifest.json"))
    parser.add_argument("--scores-out", type=Path, required=True)
    parser.add_argument(
        "--combined-fasta-out",
        type=Path,
        default=None,
        help="Multi-FASTA of every design sequence, one record per design.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    try:
        convert(
            design_paths=collect_designs(args.designs),
            native_path=args.native,
            source_structure=args.source_structure,
            engine=args.engine,
            code=args.code,
            variant=args.variant,
            checkpoint=args.checkpoint,
            design_chains=args.design_chains,
            complex_out_dir=args.complex_out_dir,
            binder_out_dir=args.binder_out_dir,
            target_fasta_out=args.target_fasta_out,
            manifest_out=args.manifest_out,
            scores_out=args.scores_out,
            combined_fasta_out=args.combined_fasta_out,
            binder_chain_override=args.binder_chain,
            target_chain_override=args.target_chain,
            target_id=args.target_id,
            include_native=args.include_native,
        )
    except (OSError, ValueError) as exc:
        logger.error("%s", exc)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
