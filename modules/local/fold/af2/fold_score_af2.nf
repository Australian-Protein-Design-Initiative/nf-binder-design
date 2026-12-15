// Score one AF2 run for fold.nf: bin/fold/score_af2_run.py runs ipSAE (bin/ipsae.py)
// on each structure the run publishes to fold/predictions/ and emits normalized
// TSV rows (via bin/fold/parse_fold_confidence.py). One process per AF2 run; rows for
// all kept models go to stdout, collected into af2_fold_scores.tsv by the
// ALPHAFOLD2 subworkflow. CPU-only (ipSAE is numpy); runs on the local executor.
//
// AF2 records its --random_seed nowhere in its output, so the run's seed is passed in
// for the score table's `seed` column. It is a channel value rather than a meta key
// because meta is part of the ALPHAFOLD2_PREDICT task hash.
include { foldParams } from '../../../../modules/local/fold/common/fold_params'

process FOLD_SCORE_AF2 {
    tag "${meta.af2_tool ?: 'af2'} ${meta.id} run${meta.af2_run}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.11'

    input:
    // run_files is the ALPHAFOLD2 predictions glob (out/<id>/**); Nextflow stages
    // it flat into this task's work dir, so score_af2_run.py reads --run-dir .
    tuple val(meta), path(run_files), val(pred_prefix), val(seed)

    output:
    stdout

    script:
    def keep = meta.af2_keep_models ?: 'all'
    def no_relax = (foldParams(params, 'af2_no_relax') instanceof Boolean ? foldParams(params, 'af2_no_relax')
        : foldParams(params, 'af2_no_relax').toString().toBoolean()) ? '--no-relax' : ''
    // See FOLD_PARSE_CONFIDENCE: without this, the ipSAE row taken is the first
    // chain pair, which is a target-target interface on a multi-chain target.
    // Every binder chain, not just the first: a multi-chain designed binder's own
    // pairs all count as the binder's, and the parser excludes the pairs internal
    // to it.
    def binder_chain = (meta.pred_binder_chains ?: []).join(',')
    """
    python3 ${projectDir}/bin/fold/score_af2_run.py \
        --run-dir . \
        --binder-chain "${binder_chain}" \
        --id "${meta.id}" \
        --tool "${meta.af2_tool ?: 'af2'}" \
        --pred-prefix "${pred_prefix}" \
        --seed "${seed}" \
        --batch "${meta.af2_run ?: ''}" \
        --msa-depth "${meta.msa_depth_tag ?: ''}" \
        --keep-models ${keep} \
        --pae-cutoff 10 \
        --dist-cutoff 10 \
        ${no_relax}
    """
}
