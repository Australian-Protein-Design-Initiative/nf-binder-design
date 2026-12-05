#!/bin/bash
# RFD4-Proteina against a glycosylated three-chain target, on M3's synbio partition.
#
# This is the case the multi-chain refold work exists for. The target is the CD1d /
# beta2m / TCR-alpha junction of 6XNG with its three N-glycans, so the contig names
# six preserved chains:
#
#   BINDER:70-110, /0, A6-180, /0, C1-114, /0, D1-111, /0, E1-2, /0, F1-2, /0, G1-3
#
# Before the assembly work, REFOLD folded the binder against chain A alone and
# reported interface scores for a complex that was never designed, with no warning.
# It now refolds against A, C and D together.
#
# The glycan chains E, F and G cannot go into a FASTA. They reach ESMFold2 through
# the folding spec instead, so this run needs no --refold_drop_unsupported_entities:
# nothing is dropped, because nothing is lost. Swap --refold_with to boltz and the
# run stops, since boltz does not read the spec.
#
# What to check in results/:
#   refold/input/targets.fasta        three records, not one
#   refold/input/target_chains.tsv    A, C, D in record order
#   refold/input/dropped_chains.txt   empty - esmfold2 folds them
#   refold/input/refold_spec.json     the whole assembly, glycans and all, with the
#                                     three Asn-NAG bonds inherited from the input
#   refold/input/refold_spec_bonds.json
#                                     seven bonds, three of them "inherited"
#   refold/input/refold_spec_bond_check.json
#                                     no errors, with the Asn-NAG bonds landing on
#                                     A:15, A:37 and A:160 - asparagines, not the
#                                     ARG/ILE/LEU a five-residue shift gave before
#   refold/predictions/               SEVEN chains per prediction: three target, one
#                                     binder, three glycans
#   refold/refold_scores.tsv          ipsae from a binder-vs-target pair, and no
#                                     refold_dropped_chains column
#   the esmfold2 task log             "spec refold_spec.json: 3 non-polymer
#                                     entity(ies), 7 bond(s)"
#
# Deliberately small: 8 designs where the production run does 100, and a refold
# ceiling of 2. This is a correctness run, not a campaign.
#
# --rfd4_target_chain / --rfd4_binder_chain are NOT set, so the chain lists are
# derived from the contig. That is the path a real run takes and the one that was
# throwing away chains C and D; setting --rfd4_target_chain A would pin it back to
# the old single-chain behaviour.

set -euo pipefail

export APPTAINER_CACHEDIR=${SINGULARITY_CACHEDIR:-$HOME/.apptainer/cache}
export NXF_APPTAINER_CACHEDIR=$APPTAINER_CACHEDIR
export NXF_OPTS='-Xms1g -Xmx4g'

# Where this checkout lives, so the example data next to this script is found.
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "${HERE}/../.." && pwd)

RUN=${RUN:-${PWD}/results-6xng-rfd4-glyco}
WORK=${WORK:-${PWD}/work-6xng-rfd4-glyco}
ACCOUNT=${SLURM_ACCOUNT:-yt41}

nextflow run "${REPO}/main.nf" \
  -c "${REPO}/conf/platforms/m3_synbio.config" \
  -work-dir "${WORK}" \
  --slurm_account "${ACCOUNT}" \
  --method rfd4_proteina \
  --rfd4_config "${HERE}/spec.yaml" \
  --outdir "${RUN}" \
  --design_name 6xng_pin_rfd4_glyco \
  --rfd4_n_designs 8 \
  --rfd4_designs_per_task 4 \
  --rfd4_batch_size 1 \
  --rfd4_num_workers 0 \
  --rfd4_seed 3000 \
  --rfd4_metrics_tags 'ppi_refolding,hotspot_conditioning' \
  --refold_with esmfold2 \
  --refold_bonds_from "${HERE}/6xng_design_target_glyco.cif" \
  --refold_sort_by='-rfd4_oracle_ppi_overall_iptm' \
  --refold_max 2 \
  -resume
