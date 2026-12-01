process RFD4_TO_FOLD_INPUTS {
    tag "${meta.id}/${meta.variant}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    // RFD4-Proteina emits structures, not sequences, so the engine itself publishes no
    // FASTA the way ProteinMPNN does. Publish the sequences read out of its designs.
    publishDir path: { "${params.outdir}/${meta.publish_subdir}" }, pattern: 'sequences/*', mode: 'copy', saveAs: { fn -> file(fn).name }

    input:
    tuple val(meta), path(designs, stageAs: 'designs/*'), path(native_structure)
    val binder_chain
    val target_chain
    val target_id

    output:
    tuple val(meta), path('fold_inputs/complex/*.fasta'), path('manifest.json'), emit: complex_bundle
    tuple val(meta), path('fold_inputs/binders/*.fasta'), path('manifest.json'), emit: binder_bundle, optional: true
    tuple val(meta), path('target.fasta'), path('manifest.json'), emit: target_bundle, optional: true
    path "${meta.id}__${meta.code}-${meta.variant}.tsv", emit: scores
    tuple val(meta), path("sequences/${meta.id}.fasta"), emit: fasta

    script:
    def binder_arg = (binder_chain && binder_chain != false) ? "--binder-chain '${binder_chain}'" : ''
    def target_arg = (target_chain && target_chain != false) ? "--target-chain '${target_chain}'" : ''
    def chains_arg = meta.design_chains ? "--design-chains '${meta.design_chains}'" : ''
    def native_flag = (meta.include_native == true) ? '--include-native' : ''
    def out_tsv = "${meta.id}__${meta.code}-${meta.variant}.tsv"
    """
    set -euo pipefail

    python3 ${projectDir}/bin/inverse_fold/rfd4_to_fold_inputs.py designs \\
        --native '${native_structure}' \\
        --source-structure '${meta.id}' \\
        --engine '${meta.engine}' \\
        --code '${meta.code}' \\
        --variant '${meta.variant}' \\
        --checkpoint '${meta.checkpoint}' \\
        --target-id '${target_id}' \\
        ${chains_arg} \\
        ${binder_arg} \\
        ${target_arg} \\
        ${native_flag} \\
        --complex-out-dir fold_inputs/complex \\
        --binder-out-dir fold_inputs/binders \\
        --target-fasta-out target.fasta \\
        --manifest-out manifest.json \\
        --scores-out '${out_tsv}' \\
        --combined-fasta-out 'sequences/${meta.id}.fasta'
    """
}
