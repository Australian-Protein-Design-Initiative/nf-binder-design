// Assemble AF2 multimer precomputed-MSA tree + features.pkl for one
// target+binder pair. Target MSAs: one jackhmmer dir or one ColabFold a3m per
// target chain, in pair-FASTA order; the binder is the last chain and is always
// query-only. Pass a single assets/dummy_files/empty for an unused slot - one
// stub, not one per chain, since staging the same file twice is a name collision.
// Uses the AF2 container so features.pkl can be built with alphafold.data
// (predict loads that pickle, not the raw msas/).
process FOLD_ASSEMBLE_AF2_MULTIMER_MSAS {
    tag "${meta.id}"

    container 'https://bioinformatics.erc.monash.edu/home/andrewperry/containers/ghcr.io-australian-protein-design-initiative-containers-alphafold2-2.3.2-custom.img'

    publishDir(
        path: "${params.outdir}/${params.fold_publish_dir ?: 'fold'}/af2/msas",
        mode: 'copy',
        saveAs: { filename ->
            def rel = filename.toString()
            return rel.startsWith("${meta.id}/") ? rel : null
        }
    )

    input:
    tuple val(meta), path(pair_fasta), path(target_msa_dirs), path(target_a3ms)

    output:
    tuple val(meta), path(pair_fasta), path("${meta.id}"), emit: msas

    script:
    def dirs = (target_msa_dirs instanceof List) ? target_msa_dirs : [target_msa_dirs]
    def a3ms = (target_a3ms instanceof List) ? target_a3ms : [target_a3ms]
    def dirs_arg = dirs.collect { "\"${it}\"" }.join(' ')
    def a3ms_arg = a3ms.collect { "\"${it}\"" }.join(' ')
    def n_targets_arg = (meta.pred_target_chains ?: []) ? "--n-targets ${(meta.pred_target_chains as List).size()}" : ''
    """
    python ${projectDir}/bin/fold/assemble_af2_multimer_msas.py \\
        --pair-fasta "${pair_fasta}" \\
        --pair-id '${meta.id}' \\
        --target-msa-dirs ${dirs_arg} \\
        --target-a3ms ${a3ms_arg} \\
        ${n_targets_arg} \\
        -o .

    python ${projectDir}/bin/fold/af2_multimer_features_from_msas.py \\
        --fasta "${pair_fasta}" \\
        --msas-dir '${meta.id}'
    """
}
