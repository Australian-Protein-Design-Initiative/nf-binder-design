/*
COMPARE_TO_REFERENCE: compare predicted complexes against the reference they came from.

Shared by REFOLD (the reference is the design the pipeline just built) and
fold_pulldown's --complex_structures path (the reference is a complex supplied on the
command line). Both ask the same question of the same kind of input, so the model
expansion and the prediction-to-reference join live here rather than in each caller.

Two things make one join serve both:

  - Predictions are keyed by binder id, and `combine` rather than `join` means one
    reference feeds as many rows as there are predictions for its binder. In REFOLD
    that is one row per engine; with several --targets it is one per (engine, target),
    with no change here.
  - FOLD_PULLDOWN_MSA always builds its pairs target first, binder second, so a
    predicted complex is chain A = target, chain B = binder for every engine. Only the
    reference-side chain ids vary, and those ride in each reference's own entry.
*/

include { REFOLD_COMPARE_COMPLEX } from '../../modules/local/refold/refold_compare_complex'
include { foldNamingTaskSamples } from '../../modules/local/fold/common/fold_naming'

include { foldParams } from '../../modules/local/fold/common/fold_params'

workflow COMPARE_TO_REFERENCE {

    take:
    ch_predictions  // FOLD_PULLDOWN_CORE.out.predictions: tuple(meta, files)
    ch_references   // tuple(String binder_id, path structure, List<String> binder_chains, List<String> target_chains)
    publish_dir     // String: directory under params.outdir for the collected table
    table_name      // String: filename for the collected table
    label_target    // Boolean: add a 'target' column. Only meaningful when one binder
                    // can be folded against several targets, as in fold_pulldown with
                    // --complex_structures; a refold has one target, where the column
                    // would hold the same value on every row.

    main:

    // One entry per predicted sample, not per fold job. A job may hold several samples
    // - --n_predictions > 1 with a larger batch size, or an engine handed the whole
    // seed list at once - and each has to be compared and interface-scored on its own.
    // (fold_batch, fold_sample) is the key throughout: the batch separates jobs, and
    // the engine's own sample label separates samples within one.
    ch_complex_models = ch_predictions
        .flatMap { meta, files ->
            foldNamingTaskSamples(meta, files, foldParams(params, 'af2_no_relax')).collect { s ->
                tuple(
                    [
                        id: meta.binder,
                        fold_tool: meta.fold_tool,
                        pair_id: meta.id,
                        target_id: label_target ? meta.target : null,
                        fold_batch: meta.fold_batch ?: 1,
                        fold_sample: s.sample,
                        pred_target_chains: meta.pred_target_chains ?: ['A'],
                        pred_binder_chains: meta.pred_binder_chains ?: ['B'],
                    ],
                    [s.model],
                )
            }
        }

    // Pair each engine's models back up with the reference they came from. combine(by: 0)
    // rather than join(): one reference feeds as many rows as there are engines (and
    // targets), and join would consume it after the first.
    ch_reference_by_id = ch_references
        .map { ref_id, structure, binder_chains, target_chains ->
            def b_chains = (binder_chains instanceof List) ? binder_chains : [binder_chains.toString()]
            def t_chains = (target_chains instanceof List) ? target_chains : [target_chains.toString()]
            tuple(ref_id.toString(), structure, b_chains, t_chains)
        }

    ch_compare_in = ch_complex_models
        .map { meta, models -> tuple(meta.id.toString(), meta, models) }
        .combine(ch_reference_by_id, by: 0)
        .map { _id, meta, models, structure, binder_chains, target_chains ->
            tuple(meta + [binder_chains: binder_chains, target_chains: target_chains], structure, models)
        }

    REFOLD_COMPARE_COMPLEX(ch_compare_in)

    ch_table = REFOLD_COMPARE_COMPLEX.out.rmsd
        .map { _meta, tsv -> tsv }
        .collectFile(
            name: table_name,
            storeDir: "${params.outdir}/${publish_dir}",
            keepHeader: true,
            skip: 1,
        )

    emit:
    rmsd = REFOLD_COMPARE_COMPLEX.out.rmsd
    models = ch_complex_models
    table = ch_table
}
