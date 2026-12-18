// Unified per-engine entity, PTM, and covalent-bond handling report for fold,
// fold_pulldown, and REFOLD.
process FOLD_ENTITY_REPORT {
    tag "${publish_label ?: 'fold'}_entity_report"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    publishDir(
        path: "${params.outdir}/${params.fold_publish_dir ?: 'fold'}",
        mode: 'copy',
        saveAs: { filename -> publish_label ? "${publish_label}_${filename}" : filename },
    )

    input:
    path spec
    val methods
    val publish_label
    path chai_dropped

    output:
    path('entity_report.tsv'), emit: report

    script:
    def method_list = (methods instanceof List) ? methods : [methods.toString()]
    def spec_arg = spec.name == 'no_fold_spec.json' ? '' : "--spec '${spec}'"
    def chai_arg = chai_dropped.name == 'empty' ? '' : "--chai-dropped '${chai_dropped}'"
    """
    set -euo pipefail

    python ${projectDir}/bin/fold/entity_report.py \\
        ${spec_arg} \\
        --methods '${method_list.join(',')}' \\
        ${chai_arg} \\
        -o entity_report.tsv
    """
}
