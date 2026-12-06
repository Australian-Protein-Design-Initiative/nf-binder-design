#!/bin/bash
# End-to-end 6XNG (glycosylated 3-chain target with inherited Asn-NAG bonds) test runner.
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "${HERE}/../../.." && pwd)

OUTDIR=${OUTDIR:-"${PWD}/results-6xng-glyco"}
WORKDIR=${WORKDIR:-"${PWD}/work-6xng-glyco"}
REFOLD_WITH=${REFOLD_WITH:-esmfold2,esmfold2_fast,af3,protenix,openfold3}
SLURM_ACCOUNT=${SLURM_ACCOUNT:-yt41}
CONFIG=${CONFIG:-"${REPO}/conf/platforms/m3.config"}

extra_args=(
  -c "${CONFIG}"
  -work-dir "${WORKDIR}"
  --slurm_account "${SLURM_ACCOUNT}"
  --method rfd4_proteina
  --rfd4_config "${HERE}/spec.yaml"
  --outdir "${OUTDIR}"
  --design_name 6xng_glyco_e2e
  --rfd4_n_designs 4
  --rfd4_designs_per_task 4
  --rfd4_batch_size 1
  --rfd4_num_workers 0
  --rfd4_seed 3001
  --rfd4_metrics_tags "ppi_refolding,hotspot_conditioning"
  --refold_with "${REFOLD_WITH}"
  --refold_drop_unsupported_entities
  --refold_bonds_from "${HERE}/6xng_design_target_glyco.cif"
  --refold_n_predictions 2
  --refold_sort_by='-rfd4_oracle_ppi_overall_iptm'
  --refold_max 1
)

if [[ -n "${AF3_MODEL_DIR:-}" ]]; then
  extra_args+=(--af3_model_dir "${AF3_MODEL_DIR}")
fi

exec nextflow run "${REPO}/main.nf" "${extra_args[@]}" "$@"
