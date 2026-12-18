#!/bin/bash
# End-to-end PDB traps test runner (--method fold on 6GSG, 7ZKM, and 1FZJ).
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "${HERE}/../../.." && pwd)

CASE=${CASE:-6gsg}
OUTDIR=${OUTDIR:-"${PWD}/results-pdb-traps-${CASE}"}
WORKDIR=${WORKDIR:-"${PWD}/work-pdb-traps-${CASE}"}
SLURM_ACCOUNT=${SLURM_ACCOUNT:-yt41}
CONFIG=${CONFIG:-"${REPO}/conf/platforms/m3.config"}

case "${CASE}" in
  6gsg)
    INPUT_CIF="${HERE}/6GSG.cif.gz"
    DEFAULT_METHODS="esmfold2_fast,af3,protenix,boltz,rf3,openfold3,chai1"
    ;;
  7zkm)
    INPUT_CIF="${HERE}/7ZKM.cif.gz"
    DEFAULT_METHODS="esmfold2_fast,af3,protenix,boltz,rf3,openfold3,chai1"
    ;;
  1fzj)
    INPUT_CIF="${HERE}/1FZJ.cif.gz"
    DEFAULT_METHODS="esmfold2_fast,boltz"
    ;;
  *)
    echo "Unsupported CASE=${CASE} (expected 6gsg, 7zkm, or 1fzj)" >&2
    exit 2
    ;;
esac

METHODS=${METHODS:-"${DEFAULT_METHODS}"}

extra_args=(
  -c "${CONFIG}"
  -work-dir "${WORKDIR}"
  --slurm_account "${SLURM_ACCOUNT}"
  --method fold
  --input "${INPUT_CIF}"
  --msa_method mmseqs2_colabfold
  --use_remote_server true
  --outdir "${OUTDIR}"
  --methods "${METHODS}"
  --drop_unsupported_entities
  --n_predictions 1
  --skip_engens true
)

if [[ -n "${AF3_MODEL_DIR:-}" ]]; then
  extra_args+=(--af3_model_dir "${AF3_MODEL_DIR}")
fi

exec nextflow run "${REPO}/main.nf" "${extra_args[@]}" "$@"
