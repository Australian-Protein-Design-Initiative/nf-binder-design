#!/bin/bash
# End-to-end multi-chain REFOLD pipeline handoff runner (rfd, rfd_partial, bindcraft, germinal).
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "${HERE}/../../.." && pwd)

METHOD=${METHOD:-rfd}
OUTDIR=${OUTDIR:-"${PWD}/results-1lat-${METHOD}"}
WORKDIR=${WORKDIR:-"${PWD}/work-1lat-${METHOD}"}
REFOLD_WITH=${REFOLD_WITH:-esmfold2_fast,boltz,openfold3}
SLURM_ACCOUNT=${SLURM_ACCOUNT:-yt41}
CONFIG=${CONFIG:-"${REPO}/conf/platforms/m3.config"}

extra_args=(
  -c "${CONFIG}"
  -work-dir "${WORKDIR}"
  --slurm_account "${SLURM_ACCOUNT}"
  --outdir "${OUTDIR}"
  --refold_with "${REFOLD_WITH}"
  --refold_n_predictions 1
  --refold_max 1
)

if [[ -n "${AF3_MODEL_DIR:-}" ]]; then
  extra_args+=(--af3_model_dir "${AF3_MODEL_DIR}")
fi

case "${METHOD}" in
  rfd)
    exec nextflow run "${REPO}/main.nf" \
      "${extra_args[@]}" \
      --method rfd \
      --input_pdb "${HERE}/germinal_pdbs/1LAT_prot_dimer.pdb" \
      --design_name 1lat_rfd \
      --contigs "[A1-71/0 B1-74/0 45-55]" \
      --hotspot_res "A40,B39" \
      --rfd_n_designs 2 \
      --rfd_batch_size 2 \
      --pmpnn_seqs_per_struct 1 \
      --pmpnn_relax_cycles 1 \
      --af2ig_recycle 1 \
      --refold_binder_chain A \
      --refold_target_chain B \
      "$@"
    ;;
  rfd_partial)
    exec nextflow run "${REPO}/main.nf" \
      "${extra_args[@]}" \
      --method rfd_partial \
      --input_pdb "${HERE}/1LAT_dimer_binder.pdb" \
      --design_name 1lat_rfd_partial \
      --binder_chain A \
      --hotspot_res "B40,C39" \
      --rfd_partial_T 10 \
      --rfd_n_partial_per_binder 2 \
      --rfd_batch_size 2 \
      --pmpnn_seqs_per_struct 1 \
      --pmpnn_relax_cycles 1 \
      --af2ig_recycle 1 \
      --refold_binder_chain A \
      --refold_target_chain B \
      "$@"
    ;;
  bindcraft)
    # BindCraft's ColabDesign save_pdb merges multi-chain targets ("A,B") into a single
    # concatenated chain A (224 aa) and writes the binder on chain B.
    exec nextflow run "${REPO}/main.nf" \
      "${extra_args[@]}" \
      --method bindcraft \
      --input_pdb "${HERE}/6XNG_CD_dimer.pdb" \
      --design_name 6xng_cd_bindcraft \
      --target_chains "A,B" \
      --binder_length_range "60-85" \
      --bindcraft_n_traj 1 \
      --bindcraft_batch_size 1 \
      --bindcraft_filters_preset "no_filters" \
      --refold_target_chain A \
      --refold_binder_chain B \
      "$@"
    ;;
  germinal)
    exec nextflow run "${REPO}/main.nf" \
      "${extra_args[@]}" \
      --method germinal \
      --germinal_config "${HERE}/germinal_1lat.yaml" \
      --germinal_pdb_dir "${HERE}/germinal_pdbs" \
      --germinal_experiment_name 1lat_dimer \
      --germinal_n_traj 4 \
      --germinal_batch_size 4 \
      --germinal_max_passing_designs 1 \
      --refold_target_chain A,B \
      --refold_binder_chain C \
      "$@"
    ;;
  *)
    echo "Unsupported METHOD=${METHOD} (expected rfd, rfd_partial, bindcraft, or germinal)" >&2
    exit 2
    ;;
esac
