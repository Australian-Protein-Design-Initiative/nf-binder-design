process INVERSE_FOLD_SCORES {
    tag "inverse_fold_scores"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    publishDir(
        path: { "${params.outdir}/${publish_base}" },
        mode: 'copy',
    )

    input:
    path tsvs, stageAs: 'tables/*'
    val publish_base

    output:
    path 'inverse_fold_scores.tsv', emit: scores

    script:
    """
    set -euo pipefail

    python3 ${projectDir}/bin/concat_tables.py \\
        --sort-by design_id \\
        tables/*.tsv \\
        -o inverse_fold_scores.tsv
    """
}
