// Sample-level join of inverse_fold_scores.tsv with refold_sample_scores.tsv
// (already joined on (id, tool, batch, model) with RMSD and DockQ by
// REFOLD_SAMPLE_SCORES / bin/refold/sample_scores.py).
process INVERSE_FOLD_COMBINE_SCORES {
    tag "combined_scores"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    publishDir(
        path: { "${params.outdir}/${publish_base}" },
        mode: 'copy',
    )

    input:
    path inverse_fold_scores
    path refold_sample_scores
    val publish_base

    output:
    path 'combined_scores.tsv', emit: scores

    script:
    """
    set -euo pipefail

    python3 ${projectDir}/bin/merge_scores.py \\
        '${inverse_fold_scores}' \\
        '${refold_sample_scores}' \\
        --keys design_id,id \\
        --drop-columns '^id\$' \\
        --first-column design_id,source_structure,engine,variant,tool,batch,model \\
        --sort-by design_id \\
        -o combined_scores.tsv
    """
}
