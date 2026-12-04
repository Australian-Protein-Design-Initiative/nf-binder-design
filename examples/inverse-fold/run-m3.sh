#!/bin/bash
set -euo pipefail

PIPELINE_DIR=../..
DEFAULT_SLURM_ACCOUNT=$(sacctmgr --parsable2 show user -s "${USER}" | tail -1 | cut -f 2 -d \|)

# Redesign chain A (binder) on fixed PD-L1 (chain B) with SolubleMPNN + HyperMPNN
# and refold with Boltz-2 on Monash M3 (SLURM).
nextflow run "${PIPELINE_DIR}/main.nf" \
  --method inverse_fold \
  --slurm_account "${DEFAULT_SLURM_ACCOUNT}" \
  --input_pdbs input/pdl1_binder.pdb \
  --pmpnn_design_chains A \
  --pmpnn_preset soluble,hyper \
  --pmpnn_weights_noise 020 \
  --pmpnn_num_seq_per_target 8 \
  --fold_include_native true \
  --refold_with boltz \
  --refold_msa_method mmseqs2_colabfold \
  --refold_use_remote_server true \
  --refold_n_predictions 3 \
  --outdir results \
  -profile slurm,m3 -resume \
  "$@"
