// Boltz-2 YAML for fold.nf / fold_pulldown.nf (monomer and multimer): one
// protein entry per chain with either the shared monomer a3m or per-chain
// key,sequence CSVs rendered by bin/fold/msa_taxonomy.py --tool boltz.

include { foldParams } from '../common/fold_params'
include { foldSpecRoleArgs } from '../common/fold_spec_entities'

process FOLD_CREATE_BOLTZ_YAML {
    tag "${meta.id}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    input:
    tuple val(meta), path(fasta), path(msas)
    path templates
    path spec

    output:
    tuple val(meta), path(yaml), path(msas), emit: yaml

    script:
    yaml = "${meta.id}.yml"
    def files = (msas instanceof List) ? msas : [msas]
    def msa_arg = files.collect { it.name }.join(' ')
    def template_chains = (meta.template_chains ?: []) as List
    // Boltz force holds a templated chain within --boltz_template_threshold of the
    // template. Off by default for fold (guide, don't over-bias an unknown), on for
    // fold_pulldown (chain structures are known; only the pose is predicted).
    def force = foldParams(params, 'boltz_template_force') != null ? foldParams(params, 'boltz_template_force') : (params.method == 'fold_pulldown')
    def templates_flag = foldParams(params, 'templates') ? [
        "--templates '${templates}'",
        template_chains ? "--template_chains ${template_chains.join(' ')}" : '',
        force ? "--template_force --template_threshold ${foldParams(params, 'boltz_template_threshold')}" : '',
    ].findAll { it }.join(' ') : ''
    def use_msa_server_flag = foldParams(params, 'use_msa_server') ? '--use_msa_server' : ''
    // meta.query_only_chains (fold_pulldown contract): chain letters that must
    // stay query-only (msa: empty) even under --use_msa_server, so the server
    // does not fetch an MSA for a chain --create_binder_msa false disabled it for.
    def query_only_chains = (meta.query_only_chains ?: []) as List
    def query_only_flag = query_only_chains ? "--query_only_chains ${query_only_chains.join(' ')}" : ''
    def drop_unsupported = foldParams(params, 'drop_unsupported_entities') ? 'drop' : 'error'
    def role_args = foldSpecRoleArgs(meta)
    // The spec reaches single-chain protein runs too: one protein chain can still
    // carry a glycan or ligand, and n_chains counts only protein records.
    def spec_arg = spec.name == 'no_fold_spec.json' ? '' : "--spec '${spec}' --on-unsupported '${drop_unsupported}' ${role_args}".trim()
    """
    ${projectDir}/bin/fold/make_boltz_complex_yaml.py \\
        --fasta ${fasta} \\
        --msa ${msa_arg} \\
        --output_yaml ${yaml} \\
        ${use_msa_server_flag} \\
        ${templates_flag} \\
        ${query_only_flag} \\
        ${spec_arg}
    """
}
