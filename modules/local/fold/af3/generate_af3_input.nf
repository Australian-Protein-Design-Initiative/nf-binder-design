// Monomer AlphaFold3 input JSON for fold.nf: one protein chain with the shared
// a3m as its unpaired MSA (paired MSA is query-only). Runs after batch fan-out
// because the per-batch seed lives in the JSON (AF3 has no --seed CLI flag).
include { af3InputModeArgs } from '../common/af3_input'

include { foldParams } from '../common/fold_params'

process GENERATE_AF3_INPUT {
    tag "${meta.id}${meta.fold_batch ? " batch${meta.fold_batch}" : ''}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    input:
    tuple val(meta), path(fasta), path(a3m)
    path templates
    path spec

    output:
    tuple val(meta), path(fasta), path('chain_*_{unpaired,paired}.a3m'), path('af3_input.json'), emit: with_json

    script:
    def template_chains = (meta.template_chains ?: []) as List
    def templates_arg = foldParams(params, 'templates') \
        ? "--templates-dir ${templates}" + (template_chains ? " --template-chains ${template_chains.join(' ')}" : '') \
        : ''
    def spec_arg = spec.name == 'no_fold_spec.json' ? '' : "--spec '${spec}'"
    // Germinal parity: see generate_af3_input_complex.nf for why these two modes exist.
    def mode_args = af3InputModeArgs(params)
    def seeds = (meta.af3_seeds ?: [meta.af3_seed]).join(' ')
    """
    python ${projectDir}/bin/fold/make_af3_input.py \\
        --fasta ${fasta} \\
        --name '${meta.id}' \\
        --a3m ${a3m} \\
        --seed ${seeds} \\
        ${mode_args} \\
        ${templates_arg} \\
        ${spec_arg} \\
        -o af3_input.json
    """
}
