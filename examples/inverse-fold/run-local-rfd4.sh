#!/bin/bash
set -euo pipefail

PIPELINE_DIR=../..

# Redesign chain A (115 aa de novo binder) on the fixed PD-L1 target (chain B)
# with RFD4-Proteina (`rfd4-generate generation=inverse_folding`) instead of
# ProteinMPNN. Needs a GPU. Designs come back as mmCIF and the sequences are
# read back out of them.
nextflow run "${PIPELINE_DIR}/main.nf" \
  --method inverse_fold \
  --input_pdbs input/pdl1_binder.pdb \
  --inverse_fold_with rfd4_proteina \
  --rfd4if_design_chains A \
  --rfd4if_n_designs 2 \
  --rfd4if_batch_size 2 \
  --rfd4if_compile_lengths false \
  --fold_include_native true \
  --outdir results-rfd4 \
  -profile local -resume \
  "$@"
