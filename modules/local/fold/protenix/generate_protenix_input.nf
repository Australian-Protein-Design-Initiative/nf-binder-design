include { foldParams } from '../common/fold_params'

process GENERATE_PROTENIX_INPUT {
    tag "${meta.id}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    input:
    tuple val(meta), path(fasta), path(a3m)
    path templates
    path spec

    output:
    tuple val(meta), path(fasta), path(a3m), path('protenix_input.json'), path('protenix_templates'), emit: with_json

    script:
    def template_chains = (meta.template_chains ?: []) as List
    def templates_arg = foldParams(params, 'templates') \
        ? "--templates-dir ${templates}" + (template_chains ? " --template-chains ${template_chains.join(' ')}" : '') \
        : ''
    def spec_arg = spec.name == 'no_fold_spec.json' ? '' : "--spec '${spec}'"
    """
    python ${projectDir}/bin/fold/make_protenix_input.py \\
        --fasta ${fasta} \\
        --name '${meta.id}' \\
        --a3m ${a3m} \\
        ${templates_arg} \\
        ${spec_arg} \\
        -o protenix_input.json
    """
}
