include { foldParams } from '../../../../modules/local/fold/common/fold_params'

process FOLD_PULLDOWN_MERGE_SCORES {
    tag "fold_pulldown_scores"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    publishDir "${params.outdir}/${params.fold_publish_dir ?: 'fold_pulldown'}", mode: 'copy'

    input:
    path scores_tsv
    path pairs_tsv

    output:
    path('fold_pulldown_scores.tsv'), emit: scores
    path('fold_pulldown_summary.tsv'), emit: summary

    script:
    """
    python3 ${projectDir}/bin/fold_pulldown_summarise.py \
        --scores '${scores_tsv}' \
        --pairs '${pairs_tsv}' \
        --scores-out fold_pulldown_scores.tsv \
        --summary-out fold_pulldown_summary.tsv \
        --consensus-metric '${foldParams(params, 'consensus_metric')}' \
        --z-stat '${foldParams(params, 'z_stat')}' \
        --z-scope '${foldParams(params, 'z_scope')}' \
        --min-pool '${foldParams(params, 'min_pool')}'
    """
}
