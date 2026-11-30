#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# ///

"""Convert Kuhlman-Lab/proteinmpnn outputs into fold-ready FASTAs, manifest, and scores TSV."""

from __future__ import annotations

import argparse
import ast
import csv
import json
import logging
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

logging.basicConfig(
    level=logging.INFO,
    format="%(levelname)s: %(message)s",
    stream=sys.stderr,
)
logger = logging.getLogger(__name__)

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

PMPNN_COLUMNS = [
    "pmpnn_score",
    "pmpnn_seq_recovery",
    "pmpnn_temperature",
    "pmpnn_model_name",
]


def _sanitize_id(raw: str) -> str:
    return re.sub(r"[^a-zA-Z0-9_.-]", "_", raw)


def _read_fasta_records(path: Path) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    header: Optional[str] = None
    seq_parts: List[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq_parts)))
                header = s[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(s)
    if header is not None:
        records.append((header, "".join(seq_parts)))
    return records


def _parse_native_header(header: str) -> Dict[str, object]:
    """Parse record 1 header:
    '{name}, score=..., fixed_chains=[], designed_chains=['A', 'B'], model_name=v_48_020'
    """
    out: Dict[str, object] = {}
    score_m = re.search(r"score=([^,\s]+)", header)
    if score_m:
        out["score"] = score_m.group(1)

    model_m = re.search(r"model_name=([^,\s]+)", header)
    if model_m:
        out["model_name"] = model_m.group(1)

    chains_m = re.search(r"designed_chains=(\[[^\]]*\])", header)
    if chains_m:
        parsed = ast.literal_eval(chains_m.group(1))
        if isinstance(parsed, list):
            out["designed_chains"] = [str(c) for c in parsed]

    return out


def _parse_design_header(header: str) -> Dict[str, str]:
    """Parse design header: 'T=0.1, sample=0, score=1.3701, seq_recovery=0.5000'."""
    out: Dict[str, str] = {}
    for token in header.split(","):
        part = token.strip()
        if "=" in part:
            key, val = part.split("=", 1)
            out[key.strip()] = val.strip()
    return out


def _designable_chains_from_specs(res_specs_path: Path, chain_order: List[str]) -> Tuple[List[str], int]:
    """Return (ordered_designable_chains, n_designable_positions) from res_specs.json."""
    with res_specs_path.open("r", encoding="utf-8") as handle:
        specs = json.load(handle)

    designable = specs.get("designable", [])
    if not isinstance(designable, list):
        raise ValueError(
            f"Unexpected 'designable' field in '{res_specs_path}': expected a list."
        )

    found = set()
    for entry in designable:
        if isinstance(entry, dict) and entry.get("chain"):
            found.add(str(entry["chain"]))
        elif isinstance(entry, str) and entry:
            found.add(entry[0])

    ordered = [c for c in chain_order if c in found]
    for c in sorted(found):
        if c not in ordered:
            ordered.append(c)
    return ordered, len(designable)


def _normalize_chain_override(raw: Optional[str]) -> List[str]:
    if not raw:
        return []
    s = raw.strip()
    if not s or s.lower() == "false":
        return []
    return [c.strip() for c in s.split(",") if c.strip()]


def _write_fasta(path: Path, records: List[Tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for hdr, seq in records:
            handle.write(f">{hdr}\n{seq}\n")


def convert(
    fasta_path: Path,
    res_specs_path: Path,
    source_structure: str,
    engine: str,
    code: str,
    variant: str,
    checkpoint: str,
    complex_out_dir: Path,
    binder_out_dir: Path,
    target_fasta_out: Optional[Path],
    manifest_out: Path,
    scores_out: Path,
    binder_chain_override: Optional[str] = None,
    target_chain_override: Optional[str] = None,
    target_id: str = "target",
    include_native: bool = False,
) -> Dict[str, object]:
    if "_and_" in source_structure:
        raise ValueError(
            f"Structure name '{source_structure}' contains '_and_', which is reserved "
            "as the pulldown pair separator."
        )
    san_struct = _sanitize_id(source_structure)

    records = _read_fasta_records(fasta_path)
    if not records:
        raise ValueError(f"FASTA '{fasta_path}' contains no records.")

    native_header, native_seq_raw = records[0]
    design_records = records[1:]
    if not design_records:
        raise ValueError(
            f"FASTA '{fasta_path}' contains only the native record and 0 designed sequences "
            "(check --pmpnn_batch_size <= --pmpnn_num_seq_per_target)."
        )

    native_info = _parse_native_header(native_header)
    native_parts = native_seq_raw.split("/")
    chain_ids = native_info.get("designed_chains")
    if not isinstance(chain_ids, list) or len(chain_ids) != len(native_parts):
        chain_ids = [chr(ord("A") + i) for i in range(len(native_parts))]

    designable_chains, n_designable_pos = _designable_chains_from_specs(res_specs_path, chain_ids)
    if n_designable_pos == 0:
        raise ValueError(
            f"Design specification '{res_specs_path}' contains 0 designable positions; "
            "nothing was redesigned."
        )

    binder_override = _normalize_chain_override(binder_chain_override)
    target_override = _normalize_chain_override(target_chain_override)

    if binder_override:
        missing_b = [c for c in binder_override if c not in chain_ids]
        if missing_b:
            raise ValueError(
                f"--refold_binder_chain '{','.join(missing_b)}' not present in FASTA chains "
                f"({', '.join(chain_ids)})."
            )
        binder_chains = binder_override
    else:
        binder_chains = list(designable_chains)

    if target_override:
        missing_t = [c for c in target_override if c not in chain_ids]
        if missing_t:
            raise ValueError(
                f"--refold_target_chain '{','.join(missing_t)}' not present in FASTA chains "
                f"({', '.join(chain_ids)})."
            )
        overlap = set(binder_chains).intersection(target_override)
        if overlap:
            raise ValueError(
                f"Binder and target chains overlap: {', '.join(sorted(overlap))}."
            )
        target_chains = target_override
    else:
        target_chains = [c for c in chain_ids if c not in binder_chains]

    # Binder mode uses FOLD_PULLDOWN_CORE + COMPARE_TO_REFERENCE, which require
    # exactly 1 fixed target chain and 1 designed binder chain.
    is_binder_mode = len(binder_chains) == 1 and len(target_chains) == 1
    refold_mode = "binder" if is_binder_mode else "whole"
    binder_chain_str = ",".join(binder_chains)
    target_chain_str = ",".join(target_chains)

    chain_index = {c: idx for idx, c in enumerate(chain_ids)}
    header_model_name = str(native_info.get("model_name", ""))

    complex_out_dir.mkdir(parents=True, exist_ok=True)
    if is_binder_mode:
        binder_out_dir.mkdir(parents=True, exist_ok=True)

    manifest_designs: Dict[str, Dict[str, object]] = {}
    score_rows: List[Dict[str, str]] = []
    identical_to_native = 0

    def emit_entry(
        design_id: str,
        parts: List[str],
        sample_label: str,
        score_val: str,
        seq_rec_val: str,
        temp_val: str,
        is_native: bool = False,
    ) -> None:
        if len(parts) != len(chain_ids):
            raise ValueError(
                f"Design '{design_id}' has {len(parts)} chain segment(s), expected {len(chain_ids)} "
                f"({', '.join(chain_ids)})."
            )
        full_seq = "/".join(parts)
        chain_lengths = ",".join(str(len(p)) for p in parts)

        complex_records = [(f"{design_id}_{cid}", seq) for cid, seq in zip(chain_ids, parts)]
        _write_fasta(complex_out_dir / f"{design_id}.fasta", complex_records)

        binder_seq = ""
        if is_binder_mode:
            b_idx = chain_index[binder_chains[0]]
            binder_seq = parts[b_idx]
            _write_fasta(binder_out_dir / f"{design_id}.fasta", [(design_id, binder_seq)])

        manifest_designs[design_id] = {
            "n_chains": len(parts),
            "seq": binder_seq if is_binder_mode else full_seq,
            "binder_chain": binder_chain_str,
            "target_chain": target_chain_str,
            "refold_mode": refold_mode,
            "is_native": is_native,
        }

        score_rows.append(
            {
                "design_id": design_id,
                "source_structure": san_struct,
                "engine": "" if is_native else engine,
                "variant": "native" if is_native else variant,
                "checkpoint": "" if is_native else checkpoint,
                "sample": sample_label,
                "n_chains": str(len(parts)),
                "chains": ",".join(chain_ids),
                "chain_lengths": chain_lengths,
                "binder_chain": binder_chain_str,
                "target_chain": target_chain_str,
                "sequence": full_seq,
                "pmpnn_score": "" if is_native else score_val,
                "pmpnn_seq_recovery": "" if is_native else seq_rec_val,
                "pmpnn_temperature": "" if is_native else temp_val,
                "pmpnn_model_name": "" if is_native else header_model_name,
            }
        )

    if include_native:
        # The native record is the input structure's own sequence. It is emitted once
        # per structure, by whichever variant the workflow put first, so attributing it
        # to that variant (and reporting that model's score for a sequence it did not
        # design) would put the shared control in one arbitrary variant's group.
        native_id = f"{san_struct}__native"
        emit_entry(
            design_id=native_id,
            parts=native_parts,
            sample_label="native",
            score_val="",
            seq_rec_val="",
            temp_val="",
            is_native=True,
        )

    for ix, (hdr, seq_raw) in enumerate(design_records, start=1):
        if seq_raw == native_seq_raw:
            identical_to_native += 1
        fields = _parse_design_header(hdr)
        design_id = f"{san_struct}__{code}-{variant}__{ix}"
        emit_entry(
            design_id=design_id,
            parts=seq_raw.split("/"),
            sample_label=str(ix),
            score_val=fields.get("score", ""),
            seq_rec_val=fields.get("seq_recovery", ""),
            temp_val=fields.get("T", ""),
        )

    if identical_to_native == len(design_records):
        logger.warning(
            "All %d designed sequence(s) for '%s' (%s) are byte-identical to native.",
            len(design_records),
            san_struct,
            variant,
        )

    target_entry: Optional[Dict[str, str]] = None
    if is_binder_mode:
        t_idx = chain_index[target_chains[0]]
        target_seq = native_parts[t_idx]
        target_entry = {"id": target_id, "seq": target_seq}
        if target_fasta_out is not None:
            _write_fasta(target_fasta_out, [(target_id, target_seq)])

    manifest: Dict[str, object] = {
        "source_structure": san_struct,
        "refold_mode": refold_mode,
        "binder_chain": binder_chain_str,
        "target_chain": target_chain_str,
        "target": target_entry,
        "designs": manifest_designs,
    }
    manifest_out.parent.mkdir(parents=True, exist_ok=True)
    manifest_out.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    scores_out.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = COMMON_COLUMNS + PMPNN_COLUMNS
    with scores_out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(score_rows)

    return manifest


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", required=True, type=Path, help="ProteinMPNN output FASTA.")
    parser.add_argument(
        "--res-specs", required=True, type=Path, help="Resolved proteinmpnn_res_specs.json."
    )
    parser.add_argument("--source-structure", required=True, help="Input structure ID.")
    parser.add_argument("--engine", default="proteinmpnn", help="Engine name.")
    parser.add_argument("--code", default="pmpnn", help="Engine short code.")
    parser.add_argument("--variant", required=True, help="Variant label.")
    parser.add_argument("--checkpoint", required=True, help="True checkpoint path/name.")
    parser.add_argument("--binder-chain", default="", help="Optional --refold_binder_chain override.")
    parser.add_argument("--target-chain", default="", help="Optional --refold_target_chain override.")
    parser.add_argument("--target-id", default="target", help="Target FASTA header ID.")
    parser.add_argument(
        "--include-native",
        action="store_true",
        help="Emit the native sequence record as <structure>__native.",
    )
    parser.add_argument(
        "--complex-out-dir",
        type=Path,
        default=Path("fold_inputs/complex"),
        help="Output directory for whole-complex FASTAs.",
    )
    parser.add_argument(
        "--binder-out-dir",
        type=Path,
        default=Path("fold_inputs/binders"),
        help="Output directory for single-chain binder FASTAs (binder mode only).",
    )
    parser.add_argument(
        "--target-fasta-out",
        type=Path,
        default=Path("target.fasta"),
        help="Output path for single-chain target FASTA (binder mode only).",
    )
    parser.add_argument(
        "--manifest-out",
        type=Path,
        default=Path("manifest.json"),
        help="Output JSON manifest path.",
    )
    parser.add_argument(
        "--scores-out",
        type=Path,
        required=True,
        help="Output scores TSV path.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    try:
        convert(
            fasta_path=args.fasta,
            res_specs_path=args.res_specs,
            source_structure=args.source_structure,
            engine=args.engine,
            code=args.code,
            variant=args.variant,
            checkpoint=args.checkpoint,
            complex_out_dir=args.complex_out_dir,
            binder_out_dir=args.binder_out_dir,
            target_fasta_out=args.target_fasta_out,
            manifest_out=args.manifest_out,
            scores_out=args.scores_out,
            binder_chain_override=args.binder_chain,
            target_chain_override=args.target_chain,
            target_id=args.target_id,
            include_native=args.include_native,
        )
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        logger.error("%s", exc)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
