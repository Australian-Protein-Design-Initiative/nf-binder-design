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
import json
import sys
from pathlib import Path

import pandas as pd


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
    parser.add_argument(
        "--binder-chain",
        help="Binder chain id in the prediction. ipsae.py writes one Type==min row "
        "per chain pair in sorted order, so without this the row merged is the first "
        "pair - a target-target interface as soon as the target has several chains.",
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
        data = json.load(f)

    # Flatten the nested dictionaries from the JSON data
    df_flat = pd.json_normalize(data, sep="_")

    # Merge IPSAE data if provided
    if args.merge_ipsae:
        try:
            # Read IPSAE TSV
            df_ipsae = pd.read_csv(args.merge_ipsae, sep="\t")
            
            # Filter for Type == 'min'
            if "Type" in df_ipsae.columns:
                row_min = df_ipsae[df_ipsae["Type"] == "min"]

                binder_rows = row_min.iloc[0:0]
                if args.binder_chain and not row_min.empty:
                    involves_binder = (row_min["Chn1"] == args.binder_chain) | (
                        row_min["Chn2"] == args.binder_chain
                    )
                    binder_rows = row_min[involves_binder]
                    if binder_rows.empty:
                        print(
                            f"Warning: no ipSAE rows for binder chain "
                            f"{args.binder_chain}; using the first chain pair, which "
                            f"may not involve the binder",
                            file=sys.stderr,
                        )

                if not binder_rows.empty:
                    # The best binder-vs-target pair. A binder on one chain of a
                    # multi-chain target has no interface with the others, which
                    # ipsae.py scores as exactly 0, so the worst pair would report 0
                    # for every such binder.
                    row_to_merge = binder_rows.loc[
                        [binder_rows["ipSAE"].astype(float).idxmax()]
                    ].copy()
                elif not row_min.empty:
                    # Take the first match (unique for Type=min on a two-chain complex)
                    row_to_merge = row_min.iloc[[0]].copy()

                if not row_min.empty:
                    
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
                else:
                    print(f"Warning: No row with Type='min' found in {args.merge_ipsae}", file=sys.stderr)
            else:
                print(f"Warning: 'Type' column not found in {args.merge_ipsae}", file=sys.stderr)
                
        except Exception as e:
            print(f"Error merging IPSAE file: {e}", file=sys.stderr)
            sys.exit(1)

    # Mean PAE off the matrix, as bin/fold/parse_fold_confidence.py does for the
    # engines whose full confidences JSON carries one.
    if args.pae_npz:
        pae_path = Path(args.pae_npz)
        if pae_path.exists() and pae_path.stat().st_size > 0:
            try:
                import numpy as np

                with np.load(pae_path) as data:
                    key = "pae" if "pae" in data else data.files[0]
                    df_flat["pae"] = float(np.nanmean(np.asarray(data[key], dtype=float)))
            except Exception as e:  # a readable structure with an unreadable PAE is not fatal
                print(f"Warning: could not read PAE from {pae_path}: {e}", file=sys.stderr)

    # Add the metadata columns to the beginning of the DataFrame
    df_flat.insert(0, "id", args.id)
    insert_at = 1
    if args.target:
        df_flat.insert(insert_at, "target", args.target)
        insert_at += 1
    if args.binder:
        df_flat.insert(insert_at, "binder", args.binder)
        insert_at += 1
    if args.model is not None:
        df_flat.insert(insert_at, "model", args.model)
        insert_at += 1
    if args.seed is not None:
        df_flat.insert(insert_at, "seed", args.seed)
        insert_at += 1
    if args.batch:
        df_flat.insert(insert_at, "batch", args.batch)
        insert_at += 1
    if args.msa_depth:
        df_flat.insert(insert_at, "msa_depth", args.msa_depth)
        insert_at += 1
    if args.original_file:
        df_flat.insert(insert_at, "original_file", args.original_file)
        insert_at += 1
    if args.predictions_file:
        df_flat.insert(insert_at, "predictions_file", args.predictions_file)
        insert_at += 1

    # Write the flattened data to stdout as a TSV
    df_flat.to_csv(sys.stdout, sep="\t", index=False, lineterminator="\n")


if __name__ == "__main__":
    main()
