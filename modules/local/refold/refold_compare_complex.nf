// Compare a refolded complex with the design it was folded from.
//
// Two comparisons, the pair BOLTZ_COMPARE_COMPLEX used to compute inline:
//   - superimpose on the target, score the binder. This is the pose metric: did the
//     binder come back in the same place against the target.
//   - superimpose and score the whole complex.
//
// Engine-agnostic: it reads structures, so it does not care which predictor wrote
// them, and it needs no GPU, so it runs in the utils container rather than in an
// engine image. The refold path pairs the design with every model the engine
// produced for it, so a run with --n_predictions > 1 gets a row per model. The refold
// hands over one sample per task, and the rows are keyed by (design, engine, batch,
// model) to match the confidence rows the fold stack writes for the same samples.
include { foldParams } from '../../../modules/local/fold/common/fold_params'

process REFOLD_COMPARE_COMPLEX {
    tag "${meta.id} ${meta.fold_tool} b${meta.fold_batch} ${meta.fold_sample}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    publishDir(
        path: "${params.outdir}/${params.refold_publish_dir ?: 'refold'}/rmsd/aligned",
        pattern: 'aligned_*/*.pdb',
        mode: 'copy',
        saveAs: { file(it).name }
    )

    input:
    // The design is staged under its own name (unique per design, and rmsd4all's
    // structure1 column keys on it); the models keep theirs, which carry the pair id
    // and sample number.
    // meta.binder_chains / meta.target_chains are the design-side chain lists, and
    // meta.pred_binder_chains / meta.pred_target_chains are the prediction-side lists.
    tuple val(meta), path(design, stageAs: 'design/*'), path(models, stageAs: 'models/*')

    output:
    tuple val(meta), path('refold_rmsd.tsv'), emit: rmsd
    path 'aligned_*/*.pdb', emit: aligned, optional: true

    script:
    def raw_binder = meta.binder_chains ?: (meta.binder_chain ? [meta.binder_chain] : null)
    def raw_target = meta.target_chains ?: (meta.target_chain ? [meta.target_chain] : null)
    if (!raw_binder || !raw_target) {
        throw new IllegalArgumentException(
            "REFOLD_COMPARE_COMPLEX ${meta.id}: meta.binder_chains and meta.target_chains are required."
        )
    }
    def binder_chains = (raw_binder instanceof List) ? raw_binder : [raw_binder.toString()]
    def target_chains = (raw_target instanceof List) ? raw_target : [raw_target.toString()]
    def raw_pred_binder = meta.pred_binder_chains ?: ['B']
    def raw_pred_target = meta.pred_target_chains ?: ['A']
    def pred_binder_chains = (raw_pred_binder instanceof List) ? raw_pred_binder : [raw_pred_binder.toString()]
    def pred_target_chains = (raw_pred_target instanceof List) ? raw_pred_target : [raw_pred_target.toString()]

    def binder_str = binder_chains.join(',')
    def target_str = target_chains.join(',')
    def pred_binder_str = pred_binder_chains.join(',')
    def pred_target_str = pred_target_chains.join(',')

    def aligned_target = foldParams(params, 'output_rmsd_aligned') ? '--output-transformed aligned_target_aligned_binder/' : ''
    def aligned_complex = foldParams(params, 'output_rmsd_aligned') ? '--output-transformed aligned_complex/' : ''
    // Only the target-aligned comparison: DockQ is defined on a receptor and a ligand,
    // and the whole-complex comparison puts both chains on both sides.
    def dockq = params.refold_dockq ? '--dockq' : ''
    // Only with several targets in play: it is what tells one binder's rows apart.
    def target_arg = meta.target_id ? "--target '${meta.target_id}'" : ''
    """
    set -euo pipefail

    # Target-aligned binder RMSD: superimpose on the target, score the binder.
    python ${projectDir}/bin/rmsd4all.py \\
        --tm-score \\
        --superimpose-chains ${target_str} \\
        --mobile-superimpose-chains ${pred_target_str} \\
        --score-chains ${binder_str} \\
        --mobile-score-chains ${pred_binder_str} \\
        ${dockq} \\
        ${aligned_target} \\
        design/ models/ > rmsd_target_aligned_binder.tsv

    # Whole-complex RMSD. Chain order is given explicitly on both sides rather than
    # left to sequence-based matching, which can pair the binder with the target when
    # the two are similar in length.
    python ${projectDir}/bin/rmsd4all.py \\
        --tm-score \\
        --superimpose-chains ${binder_str},${target_str} \\
        --mobile-superimpose-chains ${pred_binder_str},${pred_target_str} \\
        --score-chains ${binder_str},${target_str} \\
        --mobile-score-chains ${pred_binder_str},${pred_target_str} \\
        ${aligned_complex} \\
        design/ models/ > rmsd_complex.tsv

    python ${projectDir}/bin/refold/rmsd_rows.py \\
        --id '${meta.id}' \\
        --tool '${meta.fold_tool}' \\
        ${target_arg} \\
        --batch '${meta.fold_batch}' \\
        --model '${meta.fold_sample}' \\
        --table 'target_aligned_binder=rmsd_target_aligned_binder.tsv' \\
        --table 'complex=rmsd_complex.tsv' \\
        -o refold_rmsd.tsv
    """
}
