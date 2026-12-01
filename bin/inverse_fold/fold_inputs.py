#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# ///

"""Shared fold-input emission for --method inverse_fold engines.

Every inverse-folding engine ends up producing the same three things for the
refold stack: one FASTA per design (whole complex, and the binder alone in
binder mode), a manifest.json the subworkflow reads design meta from, and a
scores TSV on a common schema plus engine-specific columns. That bookkeeping
lives here so each engine adapter only has to turn its own output into a list
of per-chain sequences.
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

COMMON_COLUMNS = [
    "design_id",
    "source_structure",
    "engine",
    "variant",
    "checkpoint",
    "sample",
    "n_chains",
    "chains",
    "chain_lengths",
    "binder_chain",
    "target_chain",
    "sequence",
]


def sanitize_id(raw: str) -> str:
    return re.sub(r"[^a-zA-Z0-9_.-]", "_", raw)


def write_fasta(path: Path, records: Sequence[Tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for hdr, seq in records:
            handle.write(f">{hdr}\n{seq}\n")


def normalize_chain_override(raw: Optional[str]) -> List[str]:
    """Parse a --refold_binder_chain/--refold_target_chain value into chain ids.

    Nextflow passes the string 'false' for an unset param, so that is read as
    "no override" rather than as a chain named false.
    """
    if not raw:
        return []
    s = raw.strip()
    if not s or s.lower() == "false":
        return []
    return [c.strip() for c in s.split(",") if c.strip()]


class FoldInputs:
    """Accumulates designs for one (structure, engine, variant) and writes them out."""

    def __init__(
        self,
        source_structure: str,
        chain_ids: Sequence[str],
        designable_chains: Sequence[str],
        engine: str,
        variant: str,
        checkpoint: str,
        complex_out_dir: Path,
        binder_out_dir: Path,
        binder_chain_override: Optional[str] = None,
        target_chain_override: Optional[str] = None,
    ) -> None:
        if "_and_" in source_structure:
            raise ValueError(
                f"Structure name '{source_structure}' contains '_and_', which is reserved "
                "as the pulldown pair separator."
            )
        self.san_struct = sanitize_id(source_structure)
        self.chain_ids = list(chain_ids)
        self.engine = engine
        self.variant = variant
        self.checkpoint = checkpoint
        self.complex_out_dir = complex_out_dir
        self.binder_out_dir = binder_out_dir

        binder_override = normalize_chain_override(binder_chain_override)
        target_override = normalize_chain_override(target_chain_override)

        if binder_override:
            missing_b = [c for c in binder_override if c not in self.chain_ids]
            if missing_b:
                raise ValueError(
                    f"--refold_binder_chain '{','.join(missing_b)}' not present in structure chains "
                    f"({', '.join(self.chain_ids)})."
                )
            self.binder_chains = binder_override
        else:
            self.binder_chains = list(designable_chains)

        if target_override:
            missing_t = [c for c in target_override if c not in self.chain_ids]
            if missing_t:
                raise ValueError(
                    f"--refold_target_chain '{','.join(missing_t)}' not present in structure chains "
                    f"({', '.join(self.chain_ids)})."
                )
            overlap = set(self.binder_chains).intersection(target_override)
            if overlap:
                raise ValueError(
                    f"Binder and target chains overlap: {', '.join(sorted(overlap))}."
                )
            self.target_chains = target_override
        else:
            self.target_chains = [c for c in self.chain_ids if c not in self.binder_chains]

        # Binder mode uses FOLD_PULLDOWN_CORE + COMPARE_TO_REFERENCE, which require
        # exactly 1 fixed target chain and 1 designed binder chain.
        self.is_binder_mode = len(self.binder_chains) == 1 and len(self.target_chains) == 1
        self.refold_mode = "binder" if self.is_binder_mode else "whole"
        self.binder_chain_str = ",".join(self.binder_chains)
        self.target_chain_str = ",".join(self.target_chains)
        self.chain_index = {c: ix for ix, c in enumerate(self.chain_ids)}

        self.designs: Dict[str, Dict[str, object]] = {}
        self.rows: List[Dict[str, str]] = []

        self.complex_out_dir.mkdir(parents=True, exist_ok=True)
        if self.is_binder_mode:
            self.binder_out_dir.mkdir(parents=True, exist_ok=True)

    def add(
        self,
        design_id: str,
        parts: Sequence[str],
        sample: str,
        extra: Optional[Dict[str, str]] = None,
        is_native: bool = False,
    ) -> None:
        """Record one design, writing its complex (and binder) FASTA."""
        if len(parts) != len(self.chain_ids):
            raise ValueError(
                f"Design '{design_id}' has {len(parts)} chain segment(s), expected "
                f"{len(self.chain_ids)} ({', '.join(self.chain_ids)})."
            )
        full_seq = "/".join(parts)

        write_fasta(
            self.complex_out_dir / f"{design_id}.fasta",
            [(f"{design_id}_{cid}", seq) for cid, seq in zip(self.chain_ids, parts)],
        )

        binder_seq = ""
        if self.is_binder_mode:
            binder_seq = parts[self.chain_index[self.binder_chains[0]]]
            write_fasta(self.binder_out_dir / f"{design_id}.fasta", [(design_id, binder_seq)])

        self.designs[design_id] = {
            "n_chains": len(parts),
            "seq": binder_seq if self.is_binder_mode else full_seq,
            "binder_chain": self.binder_chain_str,
            "target_chain": self.target_chain_str,
            "refold_mode": self.refold_mode,
            "is_native": is_native,
        }

        row = {
            "design_id": design_id,
            "source_structure": self.san_struct,
            "engine": "" if is_native else self.engine,
            "variant": "native" if is_native else self.variant,
            "checkpoint": "" if is_native else self.checkpoint,
            "sample": sample,
            "n_chains": str(len(parts)),
            "chains": ",".join(self.chain_ids),
            "chain_lengths": ",".join(str(len(p)) for p in parts),
            "binder_chain": self.binder_chain_str,
            "target_chain": self.target_chain_str,
            "sequence": full_seq,
        }
        # The native record is a control the engine did not design, so it carries no
        # engine-specific scores even when the caller has values to hand.
        row.update({k: ("" if is_native else v) for k, v in (extra or {}).items()})
        self.rows.append(row)

    def write(
        self,
        manifest_out: Path,
        scores_out: Path,
        extra_columns: Sequence[str],
        native_parts: Optional[Sequence[str]] = None,
        target_fasta_out: Optional[Path] = None,
        target_id: str = "target",
        combined_fasta_out: Optional[Path] = None,
    ) -> Dict[str, object]:
        """Write manifest.json, the scores TSV, and (binder mode) the target FASTA.

        `native_parts` is the input structure's own per-chain sequences, which is
        where the fixed target sequence comes from in binder mode.

        `combined_fasta_out` is a human-readable multi-FASTA of every design, one
        record per design with chains joined by '/'. ProteinMPNN emits its own, so
        this is for engines whose native output is structures rather than sequences.
        """
        if combined_fasta_out is not None:
            write_fasta(
                combined_fasta_out,
                [(r["design_id"], r["sequence"]) for r in self.rows],
            )

        target_entry: Optional[Dict[str, str]] = None
        if self.is_binder_mode and native_parts is not None:
            target_seq = list(native_parts)[self.chain_index[self.target_chains[0]]]
            target_entry = {"id": target_id, "seq": target_seq}
            if target_fasta_out is not None:
                write_fasta(target_fasta_out, [(target_id, target_seq)])

        manifest: Dict[str, object] = {
            "source_structure": self.san_struct,
            "refold_mode": self.refold_mode,
            "binder_chain": self.binder_chain_str,
            "target_chain": self.target_chain_str,
            "target": target_entry,
            "designs": self.designs,
        }
        manifest_out.parent.mkdir(parents=True, exist_ok=True)
        manifest_out.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

        scores_out.parent.mkdir(parents=True, exist_ok=True)
        with scores_out.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=COMMON_COLUMNS + list(extra_columns),
                delimiter="\t",
                lineterminator="\n",
                restval="",
            )
            writer.writeheader()
            writer.writerows(self.rows)

        return manifest
