// Generic per-structure confidence parser for fold.nf's RF3, Protenix, AF3,
// OpenFold3, Chai-1 and ESMFold2 (incl. esmfold2_fast) engines: optionally run bin/ipsae.py on the full PAE JSON + structure, then
// bin/fold/parse_fold_confidence.py flattens the summary JSON (plus ipSAE TSV)
// into a single normalized TSV row on stdout. The RF3/Protenix subworkflows fan
// this out one call per sample and collectFile the rows into
// <tool>_fold_scores.tsv. AF2 has its own FOLD_SCORE_AF2; Boltz has
// FOLD_PARSE_BOLTZ_CONFIDENCE. CPU-only, local executor.
process FOLD_PARSE_CONFIDENCE {
    tag "${meta.id} ${tool} ${model}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.11'

    input:
    tuple val(meta), val(tool), val(model), val(original_file), val(predictions_file), path(json_file), path(ipsae_pae), path(ipsae_structure), val(do_ipsae)

    output:
    stdout

    script:
    // ESMFold2's and Chai-1's confidence files are written by bin/fold/run_esmfold2.py /
    // run_chai1.py in AF3's
    // shape (atom_plddts + chain-ordered chain_pair_iptm), so they use af3 here.
    def ipsae_fmt = tool in ['rf3', 'openfold3'] ? tool : 'af3'
    // AF3's summary JSON carries no pLDDT, and neither summary carries PAE; the
    // per-atom values are in the full confidences JSON already staged for ipSAE.
    def full_json_arg = (tool in ['af3', 'openfold3', 'chai1', 'esmfold2', 'esmfold2_fast'] && do_ipsae) ? "--full-json \"${ipsae_pae}\"" : ''
    // ipsae.py writes one Type==min row per chain pair. Without the binder chain the
    // parser takes the first, which is a target-target pair as soon as the target has
    // more than one chain. Blank for a fold that has no binder (a plain complex).
    // Every binder chain, not just the first: a multi-chain designed binder's own
    // pairs all count as the binder's, and the parser excludes the pairs internal
    // to it.
    def binder_chain = (meta.pred_binder_chains ?: []).join(',')
    """
    set -euo pipefail
    ipsae_args=()
    if [[ "${do_ipsae}" == "true" ]]; then
        # stdout is this task's TSV row, so keep ipsae.py's diagnostics off it
        python3 ${projectDir}/bin/ipsae.py --format ${ipsae_fmt} \\
            "${ipsae_pae}" "${ipsae_structure}" 10 10 >&2 \\
            || echo "ipsae.py failed for ${ipsae_structure}" >&2
        tsv=\$(ls -1 *_10_10_ipsae.tsv 2>/dev/null | head -n 1 || true)
        if [[ -n "\${tsv}" ]]; then
            ipsae_args=(--ipsae-tsv "\${tsv}")
        fi
        python3 ${projectDir}/bin/fold/run_ipsae2.py \\
            "${ipsae_structure}" "${ipsae_pae}" \\
            --summary "${json_file}" \\
            --binder-chain "${binder_chain}" \\
            --output ipsae2.tsv >&2 \\
            || echo "ipsae2 failed for ${ipsae_structure}" >&2
        if [[ -s ipsae2.tsv ]]; then
            ipsae_args+=(--ipsae2-tsv ipsae2.tsv)
        fi
    fi
    python3 ${projectDir}/bin/fold/parse_fold_confidence.py \\
        --tool "${tool}" \\
        --id "${meta.id}" \\
        --model "${model}" \\
        --batch "${meta.fold_batch ?: ''}" \\
        --msa-depth "${meta.msa_depth_tag ?: ''}" \\
        --original-file "${original_file}" \\
        --predictions-file "${predictions_file}" \\
        --json "${json_file}" \\
        --binder-chain "${binder_chain}" \\
        ${full_json_arg} \\
        "\${ipsae_args[@]}"
    """
}
