#!/bin/bash
# End-to-end 1LAT (protein homodimer + dsDNA + ZN + 2-chain binder) test runner.
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "${HERE}/../../.." && pwd)

METHOD=${METHOD:-rfd4_proteina}
OUTDIR=${OUTDIR:-"${PWD}/results-1lat-${METHOD}"}
WORKDIR=${WORKDIR:-"${PWD}/work-1lat-${METHOD}"}
REFOLD_WITH=${REFOLD_WITH:-esmfold2,esmfold2_fast,af3,protenix,openfold3}
SLURM_ACCOUNT=${SLURM_ACCOUNT:-yt41}
CONFIG=${CONFIG:-"${REPO}/conf/platforms/m3.config"}

extra_args=(
  -c "${CONFIG}"
  -work-dir "${WORKDIR}"
  --slurm_account "${SLURM_ACCOUNT}"
  --outdir "${OUTDIR}"
  --refold_with "${REFOLD_WITH}"
  --refold_n_predictions 2
  --refold_max 1
)

if [[ -n "${AF3_MODEL_DIR:-}" ]]; then
  extra_args+=(--af3_model_dir "${AF3_MODEL_DIR}")
fi

case "${METHOD}" in
  rfd4_proteina)
    exec nextflow run "${REPO}/main.nf" \
      "${extra_args[@]}" \
      --method rfd4_proteina \
      --rfd4_config "${HERE}/spec_rfd4.yaml" \
      --design_name 1lat_rfd4 \
      --rfd4_n_designs 4 \
      --rfd4_designs_per_task 4 \
      --rfd4_batch_size 1 \
      --rfd4_num_workers 0 \
      --rfd4_seed 4001 \
      --rfd4_metrics_tags "ppi_refolding,hotspot_conditioning" \
      --refold_sort_by='-rfd4_oracle_ppi_overall_iptm' \
      "$@"
    ;;
  rfd3)
    exec nextflow run "${REPO}/main.nf" \
      "${extra_args[@]}" \
      --method rfd3 \
      --rfd3_config "${HERE}/spec_rfd3.json" \
      --design_name 1lat_rfd3 \
      --rfd3_n_designs 2 \
      --rfd3_batch_size 2 \
      --mpnn_batch_size 1 \
      --rf3_batch_size 2 \
      "$@"
    ;;
  *)
    echo "Unsupported METHOD=${METHOD} (expected rfd4_proteina or rfd3)" >&2
    exit 2
    ;;
esac
