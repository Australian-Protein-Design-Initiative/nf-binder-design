include { foldParams } from '../common/fold_params'
include { foldSpecRoleArgs } from '../common/fold_spec_entities'

// OpenFold3 query JSON for fold.nf / fold_pulldown.nf (monomer and multimer).
// Monomer inputs arrive with a single a3m; multimer inputs arrive with the
// per-chain bundle whose *.protenix_unpaired.a3m files become colabfold_main.a3m
// and are re-rendered via msa_taxonomy.py --tool openfold3 into uniprot_hits.a3m.
// Bundle order is chain order, so it is kept rather than sorted by name (see
// generate_af3_input.nf). Seeds live in the per-task runner YAML, so this runs
// once per input rather than once per batch.
process GENERATE_OPENFOLD3_INPUT {
    tag "${meta.id}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    input:
    tuple val(meta), path(fasta), path(a3ms)
    path templates
    path spec

    output:
    tuple val(meta), path(fasta), path('msa_*'), path('openfold3_query.json'), path('of3_templates'), emit: with_json

    script:
    def files = (a3ms instanceof List) ? a3ms : [a3ms]
    def unpaired = files.findAll { it.name.endsWith('.protenix_unpaired.a3m') }
    def is_complex = !unpaired.isEmpty()
    def main_files = is_complex ? unpaired : files
    def main_arg = main_files.collect { it.name }.join(' ')
    def pairing_arg = is_complex \
        ? unpaired.collect { it.name.replaceFirst(/\.protenix_unpaired\.a3m$/, '.of3_pairing.a3m') }.join(' ') \
        : ''
    def pairing_flag = is_complex ? "--pairing-a3m ${pairing_arg}" : ''
    def render_pairing = is_complex \
        ? """for f in ${main_arg}; do
        python ${projectDir}/bin/fold/msa_taxonomy.py \\
            --a3m "\${f}" \\
            --tool openfold3 \\
            --chain-id "\${f%.protenix_unpaired.a3m}" \\
            --out "\${f%.protenix_unpaired.a3m}.of3_pairing.a3m"
    done""" \
        : 'true'
    def template_chains = (meta.template_chains ?: []) as List
    def templates_arg = foldParams(params, 'templates') \
        ? "--templates-dir ${templates}" + (template_chains ? " --template-chains ${template_chains.join(' ')}" : '') \
        : ''
    // The spec reaches single-chain protein runs too: one protein chain can still
    // carry a glycan or ligand, and n_chains counts only protein records.
    def drop_unsupported = foldParams(params, 'drop_unsupported_entities') ? 'drop' : 'error'
    def role_args = foldSpecRoleArgs(meta)
    def spec_arg = spec.name == 'no_fold_spec.json' \
        ? '' \
        : "--spec '${spec}' --on-unsupported '${drop_unsupported}' ${role_args}".trim()
    """
    set -euo pipefail
    ${render_pairing}

    python ${projectDir}/bin/fold/make_openfold3_input.py \\
        --fasta ${fasta} \\
        --name '${meta.id}' \\
        --a3m ${main_arg} \\
        ${pairing_flag} \\
        ${templates_arg} \\
        ${spec_arg} \\
        -o openfold3_query.json
    """
}
