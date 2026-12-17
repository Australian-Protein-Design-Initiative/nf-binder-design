include { foldParams } from '../common/fold_params'

// Monomer OpenFold3 query JSON for fold.nf: one protein chain whose MSA dir holds
// the shared a3m as colabfold_main.a3m. Seeds live in the per-task runner YAML,
// so this runs once per input rather than once per batch.
process GENERATE_OPENFOLD3_INPUT {
    tag "${meta.id}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    input:
    tuple val(meta), path(fasta), path(a3m)
    path templates
    path spec

    output:
    tuple val(meta), path(fasta), path('msa_*'), path('openfold3_query.json'), path('of3_templates'), emit: with_json

    script:
    def template_chains = (meta.template_chains ?: []) as List
    def templates_arg = foldParams(params, 'templates') \
        ? "--templates-dir ${templates}" + (template_chains ? " --template-chains ${template_chains.join(' ')}" : '') \
        : ''
    // The spec reaches the monomer path too: a single protein chain can still have
    // a glycan or a ligand bonded to it, and n_chains counts only protein records.
    def drop_unsupported = foldParams(params, 'drop_unsupported_entities') ? 'drop' : 'error'
    def spec_arg = spec.name == 'no_fold_spec.json' \
        ? '' \
        : "--spec '${spec}' --on-unsupported '${drop_unsupported}'"
    """
    python ${projectDir}/bin/fold/make_openfold3_input.py \\
        --fasta ${fasta} \\
        --name '${meta.id}' \\
        --a3m ${a3m} \\
        ${templates_arg} \\
        ${spec_arg} \\
        -o openfold3_query.json
    """
}
