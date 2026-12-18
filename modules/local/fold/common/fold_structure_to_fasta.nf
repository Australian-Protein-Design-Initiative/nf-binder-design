// The polymer protein chains of a structure, one FASTA record each - the shape
// --method fold folds a complex from.
//
// Only the amino-acid chains come out here. A nucleic acid chain, a glycan, a ligand
// or an ion has no protein sequence and simply is not in a FASTA; those reach the
// engines through the folding spec (REFOLD_SPEC) that is built from the same file.
process FOLD_STRUCTURE_TO_FASTA {
    tag "${structure.baseName}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    publishDir path: "${params.outdir}/${params.fold_publish_dir ?: 'fold'}/input", mode: 'copy'

    input:
    path structure

    output:
    path "${structure.baseName}.fasta", emit: fasta

    script:
    """
    set -euo pipefail

    python ${projectDir}/bin/pdb_to_fasta.py '${structure}' \\
        --per-chain \\
        --prefer-entity-seq \\
        -o '${structure.baseName}.fasta'

    if [ ! -s '${structure.baseName}.fasta' ]; then
        echo "ERROR: ${structure} holds no amino-acid chain to fold." >&2
        exit 1
    fi
    """
}
