// AlphaFold3 input JSON for fold.nf / fold_pulldown.nf (monomer and multimer).
// Monomer inputs arrive with a single a3m (paired MSA is query-only). Multimer
// inputs consume the per-chain bundle (*.protenix_paired.a3m + *.protenix_unpaired.a3m),
// re-rendering the unpaired files via msa_taxonomy.py --tool af3 into
// tr|ACC|ACC_SPECIES headers for pairing (Protenix's UniRef100_ACC_SPECIES headers
// do not match AF3's species regex). Bundle order is chain order (FOLD_MSA sorts
// by chain_index; FOLD_PULLDOWN_MSA emits target then binder), so it is kept
// rather than sorted by name. Runs after batch fan-out because modelSeeds lives
// in the JSON (AF3 has no --seed CLI flag).
include { af3InputModeArgs; af3InputPairedMsa } from '../common/af3_input'

include { foldParams } from '../common/fold_params'
include { foldSpecRoleArgs } from '../common/fold_spec_entities'

process GENERATE_AF3_INPUT {
    tag "${meta.id}${meta.fold_batch ? " batch${meta.fold_batch}" : ''}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    input:
    tuple val(meta), path(fasta), path(a3ms)
    path templates
    path spec

    output:
    tuple val(meta), path(fasta), path('chain_*_{unpaired,paired}.a3m'), path('af3_input.json'), emit: with_json

    script:
    def files = (a3ms instanceof List) ? a3ms : [a3ms]
    def unpaired = files.findAll { it.name.endsWith('.protenix_unpaired.a3m') }
    def is_complex = !unpaired.isEmpty()
    def main_files = is_complex ? unpaired : files
    def main_arg = main_files.collect { it.name }.join(' ')
    def template_chains = (meta.template_chains ?: []) as List
    def templates_arg = foldParams(params, 'templates') \
        ? "--templates-dir ${templates}" + (template_chains ? " --template-chains ${template_chains.join(' ')}" : '') \
        : ''
    def do_pairing = is_complex && af3InputPairedMsa(params)
    def paired_arg = do_pairing \
        ? unpaired.collect { it.name.replaceFirst(/\.protenix_unpaired\.a3m$/, '.af3_paired.a3m') }.join(' ') \
        : ''
    def paired_flag = do_pairing ? "--paired-a3m ${paired_arg}" : ''
    // --af3_paired_msa false / --af3_templates search reproduce Germinal, which
    // gives AF3 no cross-chain pairing and lets AF3's own data pipeline find
    // templates. With pairing off there is nothing to re-render, so the
    // msa_taxonomy.py pass is skipped too.
    def render_paired = do_pairing \
        ? """for f in ${main_arg}; do
        python ${projectDir}/bin/fold/msa_taxonomy.py \\
            --a3m "\${f}" \\
            --tool af3 \\
            --chain-id "\${f%.protenix_unpaired.a3m}" \\
            --out "\${f%.protenix_unpaired.a3m}.af3_paired.a3m"
    done""" \
        : 'true'
    def drop_unsupported = foldParams(params, 'drop_unsupported_entities') ? 'drop' : 'error'
    def role_args = foldSpecRoleArgs(meta)
    def spec_arg = spec.name == 'no_fold_spec.json' ? '' : "--spec '${spec}' --on-unsupported '${drop_unsupported}' ${role_args}".trim()
    def mode_args = af3InputModeArgs(params)
    def seeds = (meta.af3_seeds ?: [meta.af3_seed]).join(' ')
    """
    set -euo pipefail
    ${render_paired}

    python ${projectDir}/bin/fold/make_af3_input.py \\
        --fasta ${fasta} \\
        --name '${meta.id}' \\
        --a3m ${main_arg} \\
        ${paired_flag} \\
        --seed ${seeds} \\
        ${mode_args} \\
        ${templates_arg} \\
        ${spec_arg} \\
        -o af3_input.json
    """
}
