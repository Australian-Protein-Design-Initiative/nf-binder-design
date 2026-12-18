include { foldParams } from '../common/fold_params'
include { foldSpecRoleArgs } from '../common/fold_spec_entities'

// Protenix input JSON for fold.nf / fold_pulldown.nf (monomer and multimer).
// Monomer inputs use a single unpairedMsaPath a3m; multimer inputs receive the
// combined per-chain *.protenix_paired.a3m + *.protenix_unpaired.a3m bundle in
// chain order (do not sort by name: pulldown files use target/binder IDs).
process GENERATE_PROTENIX_INPUT {
    tag "${meta.id}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    input:
    tuple val(meta), path(fasta), path(a3ms)
    path templates
    path spec

    output:
    tuple val(meta), path(fasta), path(a3ms), path('protenix_input.json'), path('protenix_templates'), emit: with_json

    script:
    def files = (a3ms instanceof List) ? a3ms : [a3ms]
    def paired = files.findAll { it.name.endsWith('.protenix_paired.a3m') }
    def unpaired = files.findAll { it.name.endsWith('.protenix_unpaired.a3m') }
    def is_complex = !unpaired.isEmpty()
    def main_arg = (is_complex ? unpaired : files).collect { it.name }.join(' ')
    def paired_flag = (is_complex && !paired.isEmpty()) \
        ? "--paired-a3m ${paired.collect { it.name }.join(' ')}" \
        : ''
    def template_chains = (meta.template_chains ?: []) as List
    def templates_arg = foldParams(params, 'templates') \
        ? "--templates-dir ${templates}" + (template_chains ? " --template-chains ${template_chains.join(' ')}" : '') \
        : ''
    def drop_unsupported = foldParams(params, 'drop_unsupported_entities') ? 'drop' : 'error'
    def role_args = foldSpecRoleArgs(meta)
    def spec_arg = spec.name == 'no_fold_spec.json' ? '' : "--spec '${spec}' --on-unsupported '${drop_unsupported}' ${role_args}".trim()
    """
    python ${projectDir}/bin/fold/make_protenix_input.py \\
        --fasta ${fasta} \\
        --name '${meta.id}' \\
        --a3m ${main_arg} \\
        ${paired_flag} \\
        ${templates_arg} \\
        ${spec_arg} \\
        -o protenix_input.json
    """
}
