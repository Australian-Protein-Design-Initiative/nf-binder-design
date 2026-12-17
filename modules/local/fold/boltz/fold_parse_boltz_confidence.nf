// fold.nf-local confidence parser: reuses bin/parse_boltz_confidence.py (the
// same script the Boltz refold comparison modules use) without
// the target/binder metadata columns that script's binder-design callers add
// - fold.nf's meta has no target/binder split (it's a single fold target).
//
// Runs once per diffusion sample (Boltz model_0..N-1) so every one of the
// --n_predictions structures gets a row in boltz_fold_scores.tsv, not just the
// top-ranked model_0. ipSAE is merged from BOLTZ.out.ipsae_tsv (ipsae.py runs
// unconditionally in boltz.nf, once per sample); for a monomer fold there are
// no chain pairs, so the merge is a no-op (Type==min row absent).
//
// The seed is a channel value rather than a meta key on purpose: meta is part of the
// BOLTZ task hash, so adding a key there would re-run every GPU prediction to record a
// number the prediction already used. Boltz is one of only two engines that needs it
// passed at all - every engine but Boltz and AF2 writes the seed into its own sample
// names, and bin/fold/parse_fold_confidence.py reads it back out of them.
//
// The 'pae' column comes from the sample's pae_*.npz rather than the confidence
// JSON, which has no PAE in it: without that the summariser's pae_mean was blank
// for Boltz while every other engine filled it.
process FOLD_PARSE_BOLTZ_CONFIDENCE {
    tag "${meta.id}${meta.fold_batch ? "_batch${meta.fold_batch}" : ''}_model_${model}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.11'

    input:
    tuple val(meta), val(model), val(seed), val(original_file), val(predictions_file), path(json_file), path(ipsae_tsv), path(pae_npz), path(structure_file)

    output:
    stdout

    script:
    // id stays plain meta.id (matching every other engine) - batch/msa_depth
    // columns (not a mangled id) are what keep rows unique across
    // --n_predictions batches / --msa_subsample depth jobs; fold_pulldown's
    // summariser looks ids up in pairs.tsv, so a "${id}_batchN" id broke that.
    // Every binder chain, not just the first: a multi-chain designed binder's own
    // pairs all count as the binder's, and the parser excludes the pairs internal
    // to it.
    def binder_chain = (meta.pred_binder_chains ?: []).join(',')
    def do_ipsae2 = structure_file.name != 'no_ipsae_structure.cif' && pae_npz.name != 'empty_pae.npz'
    """
    set -euo pipefail
    ipsae2_args=()
    if [[ "${do_ipsae2}" == "true" ]] && [[ -s "${pae_npz}" ]] && [[ -s "${structure_file}" ]]; then
        python3 ${projectDir}/bin/fold/run_ipsae2.py \\
            "${structure_file}" "${pae_npz}" \\
            --summary "${json_file}" \\
            --binder-chain "${binder_chain}" \\
            --output ipsae2.tsv >&2 \\
            || echo "ipsae2 failed for ${structure_file}" >&2
        if [[ -s ipsae2.tsv ]]; then
            ipsae2_args=(--ipsae2-tsv ipsae2.tsv)
        fi
    fi
    python3 ${projectDir}/bin/parse_boltz_confidence.py \\
        --json "${json_file}" \\
        --id "${meta.id}" \\
        --model "${model}" \\
        --seed "${seed}" \\
        --batch "${meta.fold_batch ?: ''}" \\
        --msa-depth "${meta.msa_depth_tag ?: ''}" \\
        --original-file "${original_file}" \\
        --predictions-file "${predictions_file}" \\
        --merge-ipsae "${ipsae_tsv}" \\
        --binder-chain "${binder_chain}" \\
        --pae-npz "${pae_npz}" \\
        "\${ipsae2_args[@]}"
    """
}
