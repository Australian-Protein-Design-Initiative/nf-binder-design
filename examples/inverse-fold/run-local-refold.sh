#!/bin/bash
set -euo pipefail

PIPELINE_DIR=../..

# Redesign chain A (binder) on fixed PD-L1 (chain B) and refold every design
# (plus the native binder control) with Boltz-2, scoring target-aligned binder
# RMSD and DockQ against the input structure.
nextflow run "${PIPELINE_DIR}/main.nf" \
  --method inverse_fold \
  --input_pdbs input/pdl1_binder.pdb \
  --pmpnn_design_chains A \
  --pmpnn_preset soluble,hyper \
  --pmpnn_weights_noise 020 \
  --pmpnn_num_seq_per_target 2 \
  --fold_include_native true \
  --refold_with boltz \
  --refold_n_predictions 2 \
  --outdir results-refold \
  -profile local -resume \
  "$@"
