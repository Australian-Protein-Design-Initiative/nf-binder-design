// Whole-structure RMSD/TM-score comparison against the input PDB for
// --method inverse_fold whole-structure mode (monomers, all-designable
// complexes, or 3+ chain complexes where DockQ and target-aligned binder
// scoring do not apply).
include { foldParams } from '../../../modules/local/fold/common/fold_params'

process COMPARE_WHOLE_STRUCTURE {
    tag "${meta.id} ${meta.fold_tool} b${meta.fold_batch} ${meta.fold_sample}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    publishDir(
        path: "${params.outdir}/${params.refold_publish_dir ?: 'inverse-fold/refold'}/rmsd/aligned",
        pattern: 'aligned_complex/*.pdb',
        mode: 'copy',
        saveAs: { file(it).name },
    )

    input:
    tuple val(meta), path(reference, stageAs: 'reference/*'), path(models, stageAs: 'models/*')

    output:
    tuple val(meta), path('whole_rmsd.tsv'), emit: rmsd
    path 'aligned_complex/*.pdb', emit: aligned, optional: true

    script:
    def aligned_complex = foldParams(params, 'output_rmsd_aligned') ? '--output-transformed aligned_complex/' : ''
    """
    set -euo pipefail

    python3 ${projectDir}/bin/rmsd4all.py \\
        --tm-score \\
        ${aligned_complex} \\
        reference/ models/ > rmsd_complex.tsv

    python3 ${projectDir}/bin/refold/rmsd_rows.py \\
        --id '${meta.id}' \\
        --tool '${meta.fold_tool}' \\
        --batch '${meta.fold_batch}' \\
        --model '${meta.fold_sample}' \\
        --table 'complex=rmsd_complex.tsv' \\
        -o whole_rmsd.tsv
    """
}
