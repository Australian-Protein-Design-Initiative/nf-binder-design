#!/bin/bash
set -euo pipefail

PIPELINE_DIR=../..

# Redesign chain A (115 aa de novo binder) on the fixed PD-L1 target (chain B)
# with both SolubleMPNN and HyperMPNN at 0.20 A noise, saving probability heatmaps.
nextflow run "${PIPELINE_DIR}/main.nf" \
  --method inverse_fold \
  --input_pdbs input/pdl1_binder.pdb \
  --pmpnn_design_chains A \
  --pmpnn_preset soluble,hyper \
  --pmpnn_weights_noise 020 \
  --pmpnn_num_seq_per_target 2 \
  --pmpnn_dump_probs true \
  --fold_include_native true \
  --outdir results \
  -profile local -resume \
  "$@"
