include { foldParams } from '../common/fold_params'

process GENERATE_RF3_FOLD_INPUT {
    tag "${meta.id}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    input:
    tuple val(meta), path(fasta), path(a3m)
    path templates
    path spec

    output:
    tuple val(meta), path(fasta), path(a3m), path('rf3_fold.json'), path('rf3_templates'), emit: with_json

    script:
    def template_chains = (meta.template_chains ?: []) as List
    def templates_arg = foldParams(params, 'templates') \
        ? "--templates-dir ${templates}" + (template_chains ? " --template-chains ${template_chains.join(' ')}" : '') \
        : ''
    def drop_unsupported = foldParams(params, 'drop_unsupported_entities') ? 'drop' : 'error'
    def spec_arg = spec.name == 'no_fold_spec.json' ? '' : "--spec '${spec}' --on-unsupported '${drop_unsupported}'"
    """
    python ${projectDir}/bin/fold/make_rf3_fold_spec.py \\
        --fasta ${fasta} \\
        --name '${meta.id}' \\
        --a3m ${a3m} \\
        ${templates_arg} \\
        ${spec_arg} \\
        -o rf3_fold.json
    """
}
