include { foldParams } from '../common/fold_params'

// Multimer RF3 input JSON for fold.nf: one {seq, chain_id, msa_path} component
// per chain, each pointing at that chain's TaxID=-annotated a3m (rendered by
// bin/fold/msa_taxonomy.py --tool rf3). RF3/atomworks pairs chains internally by
// matching TaxID=<n>. a3ms arrive as a chain-ordered list (FOLD_MSA); each is
// staged alongside the JSON so RF3_FOLD finds them by basename.
process GENERATE_RF3_FOLD_INPUT_COMPLEX {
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
    def spec_arg = spec.name == 'no_fold_spec.json' ? '' : "--spec '${spec}' --on-unsupported '${drop_unsupported}'"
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
