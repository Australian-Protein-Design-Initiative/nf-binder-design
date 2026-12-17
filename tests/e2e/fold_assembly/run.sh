#!/bin/bash
# End-to-end mmCIF assembly test runner for --method fold and --method fold_pulldown
# using the 6XNG glycosylated 3-chain + V8P assembly.
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "${HERE}/../../.." && pwd)
TARGET_CIF="${REPO}/tests/e2e/6xng_glyco/6xng_design_target_glyco.cif"

MODE=${MODE:-fold}
OUTDIR=${OUTDIR:-"${PWD}/results-${MODE}-assembly"}
WORKDIR=${WORKDIR:-"${PWD}/work-${MODE}-assembly"}
METHODS=${METHODS:-esmfold2_fast,boltz,chai1,rf3,openfold3}
SLURM_ACCOUNT=${SLURM_ACCOUNT:-yt41}
CONFIG=${CONFIG:-"${REPO}/conf/platforms/m3.config"}

common_args=(
  -c "${CONFIG}"
  -work-dir "${WORKDIR}"
  --slurm_account "${SLURM_ACCOUNT}"
  --outdir "${OUTDIR}"
  --methods "${METHODS}"
  --drop_unsupported_entities
  --n_predictions 1
  --skip_engens true
)

if [[ -n "${AF3_MODEL_DIR:-}" ]]; then
  common_args+=(--af3_model_dir "${AF3_MODEL_DIR}")
fi

case "${MODE}" in
  fold)
    exec nextflow run "${REPO}/main.nf" \
      --method fold \
      --input "${TARGET_CIF}" \
      --msa_method mmseqs2_colabfold \
      --use_remote_server true \
      "${common_args[@]}" \
      "$@"
    ;;
  fold_pulldown)
    exec nextflow run "${REPO}/main.nf" \
      --method fold_pulldown \
      --targets "${TARGET_CIF}" \
      --binders "${HERE}/binders.fasta" \
      "${common_args[@]}" \
      "$@"
    ;;
  *)
    echo "Unsupported MODE=${MODE} (expected fold or fold_pulldown)" >&2
    exit 2
    ;;
esac
