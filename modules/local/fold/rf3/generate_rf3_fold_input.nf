include { foldParams } from '../common/fold_params'
include { foldSpecRoleArgs } from '../common/fold_spec_entities'

// RF3 input JSON for fold.nf / fold_pulldown.nf (monomer and multimer): emits
// {seq, chain_id, msa_path} components for the single a3m or the chain-ordered
// TaxID=-annotated per-chain a3m bundle.
process GENERATE_RF3_FOLD_INPUT {
    tag "${meta.id}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    input:
    tuple val(meta), path(fasta), path(a3ms)
    path templates
    path spec

    output:
    tuple val(meta), path(fasta), path(a3ms), path('rf3_fold.json'), path('rf3_templates'), emit: with_json

    script:
    def files = (a3ms instanceof List) ? a3ms : [a3ms]
    def a3m_arg = files.collect { it.name }.join(' ')
    def template_chains = (meta.template_chains ?: []) as List
    def templates_arg = foldParams(params, 'templates') \
        ? "--templates-dir ${templates}" + (template_chains ? " --template-chains ${template_chains.join(' ')}" : '') \
        : ''
    def drop_unsupported = foldParams(params, 'drop_unsupported_entities') ? 'drop' : 'error'
    def role_args = foldSpecRoleArgs(meta)
    def spec_arg = spec.name == 'no_fold_spec.json' ? '' : "--spec '${spec}' --on-unsupported '${drop_unsupported}' ${role_args}".trim()
    """
    python ${projectDir}/bin/fold/make_rf3_fold_spec.py \\
        --fasta ${fasta} \\
        --name '${meta.id}' \\
        --a3m ${a3m_arg} \\
        ${templates_arg} \\
        ${spec_arg} \\
        -o rf3_fold.json
    """
}
