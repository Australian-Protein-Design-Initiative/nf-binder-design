process PROTEINMPNN_TO_FOLD_INPUTS {
    tag "${meta.id}/${meta.variant}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    input:
    tuple val(meta), path(fasta), path(res_specs_json)
    val binder_chain
    val target_chain
    val target_id

    output:
    tuple val(meta), path('fold_inputs/complex/*.fasta'), path('manifest.json'), emit: complex_bundle
    tuple val(meta), path('fold_inputs/binders/*.fasta'), path('manifest.json'), emit: binder_bundle, optional: true
    tuple val(meta), path('target.fasta'), path('manifest.json'), emit: target_bundle, optional: true
    path "${meta.id}__${meta.code}-${meta.variant}.tsv", emit: scores

    script:
    def binder_arg = (binder_chain && binder_chain != false) ? "--binder-chain '${binder_chain}'" : ''
    def target_arg = (target_chain && target_chain != false) ? "--target-chain '${target_chain}'" : ''
    def native_flag = (meta.include_native == true) ? '--include-native' : ''
    def out_tsv = "${meta.id}__${meta.code}-${meta.variant}.tsv"
    """
    set -euo pipefail

    python3 ${projectDir}/bin/inverse_fold/proteinmpnn_to_fold_inputs.py \\
        --fasta '${fasta}' \\
        --res-specs '${res_specs_json}' \\
        --source-structure '${meta.id}' \\
        --engine '${meta.engine}' \\
        --code '${meta.code}' \\
        --variant '${meta.variant}' \\
        --checkpoint '${meta.checkpoint}' \\
        --target-id '${target_id}' \\
        ${binder_arg} \\
        ${target_arg} \\
        ${native_flag} \\
        --complex-out-dir fold_inputs/complex \\
        --binder-out-dir fold_inputs/binders \\
        --target-fasta-out target.fasta \\
        --manifest-out manifest.json \\
        --scores-out '${out_tsv}'
    """
}
