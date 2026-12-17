#!/usr/bin/env python
# /// script
# requires-python = ">=3.8"
# dependencies = [
#     "pandas",
#     "numpy",
# ]
# ///

"""
Parse Boltz confidence JSON files and output flattened TSV.

This script takes a Boltz confidence JSON file and flattens it into a TSV format,
adding metadata columns for design ID, target, and binder names.
"""

import argparse
import csv
import json
import math
import string
import sys
from pathlib import Path

import pandas as pd


def _num(val):
    if val is None:
        return None
    try:
        x = float(val)
    except (TypeError, ValueError):
        return None
    return None if (math.isnan(x) or math.isinf(x)) else x


def _boltz_chain_label(key: str):
    key = str(key).strip()
    if key.isdigit():
        idx = int(key)
        return string.ascii_uppercase[idx] if 0 <= idx < len(string.ascii_uppercase) else None
    return key or None


def _iptm_binder(conf_data: dict, binder_chain: str):
    """Best inter-chain ipTM crossing the binder-target boundary from pair_chains_iptm."""
    binders = {c.strip() for c in str(binder_chain or "").split(",") if c.strip()}
    if not binders:
        return None
    pair_iptm = conf_data.get("pair_chains_iptm")
    if not isinstance(pair_iptm, dict) or not pair_iptm:
        return None
    values = []
    for k1, sub in pair_iptm.items():
        if not isinstance(sub, dict):
            continue
        c1 = _boltz_chain_label(k1)
        if not c1:
            continue
        for k2, val in sub.items():
            c2 = _boltz_chain_label(k2)
            if not c2 or c1 == c2:
                continue
            if (c1 in binders) != (c2 in binders):
                v = _num(val)
                if v is not None:
                    values.append(v)
    return max(values) if values else None


def _read_ipsae2(path: str, binder_chain: str):
    """Return DunbrackLab IPSAE2 score from its TSV output (matching parse_fold_confidence)."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if not rows:
        return None

    binders = {c.strip() for c in str(binder_chain or "").split(",") if c.strip()}
    if not binders:
        vals = [v for v in (_num(r.get("ipsae")) for r in rows) if v is not None]
        return max(vals) if vals else None

    has_target_group = any(r.get("mol1") == "target" or r.get("mol2") == "target" for r in rows)

    def _is_binder_side(chn, mol):
        return mol == "binder" or (len(binders) == 1 and chn in binders)

    def _is_target_side(chn, mol):
        return mol == "target" or (not has_target_group and "+" not in chn and chn not in binders)

    assembly_vals = []
    cross_vals = []
    for r in rows:
        val = _num(r.get("ipsae"))
        if val is None:
            continue
        c1, c2 = r.get("chn1", ""), r.get("chn2", "")
        m1, m2 = r.get("mol1", ""), r.get("mol2", "")
        if (_is_binder_side(c1, m1) and _is_target_side(c2, m2)) or (
            _is_target_side(c1, m1) and _is_binder_side(c2, m2)
        ):
            assembly_vals.append(val)
        s1 = {x for x in c1.split("+") if x}
        s2 = {x for x in c2.split("+") if x}
        if s1 and s2 and ((s1 <= binders and not (s2 & binders)) or (s2 <= binders and not (s1 & binders))):
            cross_vals.append(val)

    chosen = assembly_vals if assembly_vals else cross_vals
    return max(chosen) if chosen else None


def main():
    parser = argparse.ArgumentParser(description="Parse Boltz confidence JSON to TSV")
    parser.add_argument("--json", required=True, help="Path to confidence JSON file")
    parser.add_argument("--id", required=True, help="Design ID")
    parser.add_argument("--target", help="Target name (optional)")
    parser.add_argument("--binder", help="Binder name (optional)")
    parser.add_argument("--model", help="Model/sample index (optional); adds a 'model' column")
    parser.add_argument("--seed", help="Seed this Boltz job ran with; adds a 'seed' column. "
                        "Boltz puts nothing about the seed in its output names, so this is "
                        "the only record of it.")
    parser.add_argument("--batch", help="fold.nf batch index (optional); adds a 'batch' column")
    parser.add_argument("--msa-depth", help="fold.nf MSA subsample depth tag (optional); adds a 'msa_depth' column")
    parser.add_argument("--original-file", help="Engine-native structure filename (optional); adds 'original_file'")
    parser.add_argument("--predictions-file", help="Renamed name in fold/predictions/ (optional); adds 'predictions_file'")
    parser.add_argument("--merge-ipsae", help="Path to *_ipsae.tsv file to merge (optional)")
    parser.add_argument("--ipsae2-tsv", help="Path to IPSAE2 TSV output (optional)")
    parser.add_argument(
        "--binder-chain",
        help="Comma-separated binder chain id(s) in the prediction. ipsae.py writes one "
        "Type==min row per chain pair in sorted order, so without this the row merged is "
        "the first pair - a target-target interface as soon as the target has several chains.",
    )
    parser.add_argument(
        "--pae-npz",
        help="Path to the sample's pae_*.npz (optional); adds a 'pae' column holding the "
        "mean of the PAE matrix. Boltz's confidence JSON carries no PAE, so without this "
        "the pae column is empty for Boltz while every other engine fills it. A missing or "
        "zero-byte file is treated as 'no PAE available'.",
    )

    args = parser.parse_args()

    # Read the JSON file
    with open(args.json, "r") as f:
        conf_data = json.load(f)

    binders = {c.strip() for c in str(args.binder_chain or "").split(",") if c.strip()}

    # Build a fixed metric schema so collectFile(keepHeader: true, skip: 1) never
    # shifts columns when samples have different chain counts or optional metrics.
    # Drop legacy A-B ipsae_min when --binder-chain is set so merge_fold_scores.py
    # can never promote a target-target A-B score as the binder score.
    scalar_conf = {
        k: v
        for k, v in conf_data.items()
        if not isinstance(v, (dict, list))
        and not (binders and k in ("ipsae_min", "ipsae_binder_target", "ipsae_target_binder"))
    }
    df_flat = pd.DataFrame([scalar_conf])

    # Merge IPSAE data if provided
    if args.merge_ipsae:
        try:
            # Read IPSAE TSV
            df_ipsae = pd.read_csv(args.merge_ipsae, sep="\t")

            # Filter for Type == 'min'
            if "Type" in df_ipsae.columns:
                row_min = df_ipsae[df_ipsae["Type"] == "min"]

                row_to_merge = None
                if binders and not row_min.empty:
                    chn1 = row_min["Chn1"].astype(str)
                    chn2 = row_min["Chn2"].astype(str)
                    # Cross-boundary pairs only: exclude target-target and binder-internal pairs.
                    cross = chn1.isin(binders) ^ chn2.isin(binders)
                    binder_rows = row_min[cross]
                    if binder_rows.empty:
                        print(
                            f"Warning: no ipSAE rows pairing binder chain(s) "
                            f"{','.join(sorted(binders))} with a target chain; "
                            f"leaving ipSAE metrics empty",
                            file=sys.stderr,
                        )
                    else:
                        scores = pd.to_numeric(binder_rows["ipSAE"], errors="coerce")
                        best_idx = scores.idxmax() if scores.notna().any() else binder_rows.index[0]
                        row_to_merge = binder_rows.loc[[best_idx]].copy()
                elif not row_min.empty:
                    # Take the first match (unique for Type=min on a two-chain complex)
                    row_to_merge = row_min.iloc[[0]].copy()

                if row_to_merge is not None:
                    # Identify columns to exclude
                    cols_to_exclude = {"Chn1", "Chn2", "PAE", "Dist", "nres1", "nres2",
                                       "dist1", "dist2", "Type", "Model"}
                    cols_to_drop = [c for c in row_to_merge.columns
                                    if c in cols_to_exclude or c.startswith("d0") or c.startswith("n0")]

                    row_to_merge.drop(columns=cols_to_drop, inplace=True, errors="ignore")

                    # Rename ipSAE to ipSAE_min
                    if "ipSAE" in row_to_merge.columns:
                        row_to_merge.rename(columns={"ipSAE": "ipSAE_min"}, inplace=True)

                    # Merge with df_flat
                    df_flat = pd.concat([df_flat.reset_index(drop=True),
                                         row_to_merge.reset_index(drop=True)], axis=1)
                elif row_min.empty:
                    print(f"Warning: No row with Type='min' found in {args.merge_ipsae}", file=sys.stderr)
            else:
                print(f"Warning: 'Type' column not found in {args.merge_ipsae}", file=sys.stderr)

        except Exception as e:
            print(f"Error merging IPSAE file: {e}", file=sys.stderr)
            sys.exit(1)

    iptm_b = _iptm_binder(conf_data, args.binder_chain)
    if iptm_b is not None:
        df_flat["iptm_binder"] = iptm_b

    if args.ipsae2_tsv:
        ipsae2_path = Path(args.ipsae2_tsv)
        if ipsae2_path.exists() and ipsae2_path.stat().st_size > 0:
            try:
                ipsae2_val = _read_ipsae2(str(ipsae2_path), args.binder_chain)
                if ipsae2_val is not None:
                    df_flat["ipsae2"] = ipsae2_val
            except Exception as e:
                print(f"Warning: could not read IPSAE2 from {ipsae2_path}: {e}", file=sys.stderr)

    # Mean PAE off the matrix, as bin/fold/parse_fold_confidence.py does for the
    # engines whose full confidences JSON carries one.
    if args.pae_npz:
        pae_path = Path(args.pae_npz)
        if pae_path.exists() and pae_path.stat().st_size > 0:
            try:
                import numpy as np

                with np.load(pae_path) as npz:
                    key = "pae" if "pae" in npz else npz.files[0]
                    df_flat["pae"] = float(np.nanmean(np.asarray(npz[key], dtype=float)))
            except Exception as e:  # a readable structure with an unreadable PAE is not fatal
                print(f"Warning: could not read PAE from {pae_path}: {e}", file=sys.stderr)

    # Enforce a fixed column order for all metric columns so concatenated per-sample
    # TSVs stay aligned even when some samples lack optional metrics (e.g. ipsae2, pae).
    fixed_metrics = [
        "confidence_score",
        "ptm",
        "iptm",
        "ligand_iptm",
        "protein_iptm",
        "complex_plddt",
        "complex_iplddt",
        "complex_pde",
        "complex_ipde",
        "pae",
        "ipSAE_min",
        "ipSAE_d0chn",
        "ipSAE_d0dom",
        "pDockQ",
        "pDockQ2",
        "LIS",
        "iptm_binder",
        "ipsae2",
    ]
    if not binders and "ipsae_min" in df_flat.columns:
        fixed_metrics.append("ipsae_min")
    for col in fixed_metrics:
        if col not in df_flat.columns:
            df_flat[col] = ""

    meta_cols = ["id"]
    df_flat.insert(0, "id", args.id)
    insert_at = 1
    if args.target:
        df_flat.insert(insert_at, "target", args.target)
        meta_cols.append("target")
        insert_at += 1
    if args.binder:
        df_flat.insert(insert_at, "binder", args.binder)
        meta_cols.append("binder")
        insert_at += 1
    if args.model is not None:
        df_flat.insert(insert_at, "model", args.model)
        meta_cols.append("model")
        insert_at += 1
    if args.seed is not None:
        df_flat.insert(insert_at, "seed", args.seed)
        meta_cols.append("seed")
        insert_at += 1
    if args.batch:
        df_flat.insert(insert_at, "batch", args.batch)
        meta_cols.append("batch")
        insert_at += 1
    if args.msa_depth:
        df_flat.insert(insert_at, "msa_depth", args.msa_depth)
        meta_cols.append("msa_depth")
        insert_at += 1
    if args.original_file:
        df_flat.insert(insert_at, "original_file", args.original_file)
        meta_cols.append("original_file")
        insert_at += 1
    if args.predictions_file:
        df_flat.insert(insert_at, "predictions_file", args.predictions_file)
        meta_cols.append("predictions_file")
        insert_at += 1

    df_flat = df_flat[meta_cols + fixed_metrics]

    # Write the flattened data to stdout as a TSV
    df_flat.to_csv(sys.stdout, sep="\t", index=False, lineterminator="\n")


if __name__ == "__main__":
    main()
