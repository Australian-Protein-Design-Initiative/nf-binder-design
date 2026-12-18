/*
FOLD_PREDICT: run selected structure predictors and merge scores.

Takes per-engine MSA-ready channels from FOLD_MSA (or FOLD_PULLDOWN_MSA) and
dispatches ALPHAFOLD2 / BOLTZ_FOLD / ROSETTAFOLD3_FOLD / PROTENIX_FOLD /
ALPHAFOLD3_FOLD / OPENFOLD3_FOLD / CHAI1_FOLD / ESMFOLD2_FOLD (esmfold2 and
esmfold2_fast), then
merges per-tool score TSVs into fold_scores.tsv. Optional EnGens clustering.
*/

include { ALPHAFOLD2 } from './alphafold2'
include { ALPHAFOLD2 as ALPHAFOLD2_MONO } from './alphafold2'
include { BOLTZ_FOLD } from './boltz_fold'
include { ROSETTAFOLD3_FOLD } from './rosettafold3_fold'
include { PROTENIX_FOLD } from './protenix_fold'
include { ALPHAFOLD3_FOLD } from './alphafold3_fold'
include { OPENFOLD3_FOLD } from './openfold3_fold'
include { CHAI1_FOLD } from './chai1_fold'
include { ESMFOLD2_FOLD } from './esmfold2_fold'
include { ESMFOLD2_FOLD as ESMFOLD2_FAST_FOLD } from './esmfold2_fold'
include { ENGENS_CLUSTER } from './engens'
include { FOLD_MERGE_SCORES } from '../../modules/local/fold/common/fold_merge_scores'
include { FOLD_ENTITY_REPORT } from '../../modules/local/fold/common/fold_entity_report'

workflow FOLD_PREDICT {
    take:
    ch_af2_in      // tuple(meta, fasta, msas_dir, a3m) - may be empty if af2 not selected
    ch_for_boltz   // from FOLD_MSA / FOLD_PULLDOWN_MSA
    ch_for_rf3
    ch_for_protenix
    ch_for_af3
    ch_for_openfold3 // also feeds Chai-1, which takes the same bundle
    ch_for_esmfold2
    ch_for_esmfold2_fast
    ch_templates   // value: FOLD_TEMPLATES directory (or placeholder)
    methods        // List<String>
    publish_label  // String: prefix for the merged scores file ('' for the only fold run)
    // The whole designed assembly as an AF3 JSON: the non-polymer entities, bonds and
    // modifications a pair FASTA cannot carry. Handed to every engine that supports
    // non-protein entities (esmfold2, esmfold2_fast, af3, protenix, openfold3, chai1,
    // boltz, rf3); AF2/AF2-monomer stay protein-only. A fold run with nothing to overlay
    // passes assets/dummy_files/no_fold_spec.json.
    ch_spec

    main:
    // Every engine's predictions carry meta.fold_tool. ENGENS_CLUSTER uses it to rename
    // structures collision-free (several engines share *_seed_S_sample_N_model.cif), and
    // REFOLD uses it to tell foldNamingModelStructures which naming rule picks the model structures out
    // of an engine's output.
    ch_af2_pred = Channel.empty()
    ch_af2_mono_pred = Channel.empty()
    ch_boltz_pred = Channel.empty()
    ch_rf3_pred = Channel.empty()
    ch_protenix_pred = Channel.empty()
    ch_af3_pred = Channel.empty()
    ch_openfold3_pred = Channel.empty()
    ch_chai1_pred = Channel.empty()
    ch_chai1_dropped = Channel.empty()
    ch_esmfold2_pred = Channel.empty()
    ch_esmfold2_fast_pred = Channel.empty()
    ch_scores = Channel.empty()

    if ('af2' in methods) {
        ALPHAFOLD2(ch_af2_in, 'af2', ch_templates, publish_label)
        ch_af2_pred = ALPHAFOLD2.out.predictions.map { meta, files -> [meta + [fold_tool: 'af2'], files] }
        ch_scores = ch_scores.mix(ALPHAFOLD2.out.tsv)
    }
    // af2_mono reuses the same per-chain MSA directories as af2 - it only assembles
    // them into features.pkl differently (block diagonal, one chain-break jump).
    if ('af2_mono' in methods) {
        ALPHAFOLD2_MONO(ch_af2_in, 'af2_mono', ch_templates, publish_label)
        ch_af2_mono_pred = ALPHAFOLD2_MONO.out.predictions.map { meta, files -> [meta + [fold_tool: 'af2_mono'], files] }
        ch_scores = ch_scores.mix(ALPHAFOLD2_MONO.out.tsv)
    }
    if ('boltz' in methods) {
        BOLTZ_FOLD(ch_for_boltz, ch_templates, ch_spec, publish_label)
        ch_boltz_pred = BOLTZ_FOLD.out.predictions.map { meta, files -> [meta + [fold_tool: 'boltz'], files] }
        ch_scores = ch_scores.mix(BOLTZ_FOLD.out.tsv)
    }
    if ('rf3' in methods) {
        ROSETTAFOLD3_FOLD(ch_for_rf3, ch_templates, ch_spec, publish_label)
        ch_rf3_pred = ROSETTAFOLD3_FOLD.out.predictions.map { meta, files -> [meta + [fold_tool: 'rf3'], files] }
        ch_scores = ch_scores.mix(ROSETTAFOLD3_FOLD.out.tsv)
    }
    if ('protenix' in methods) {
        PROTENIX_FOLD(ch_for_protenix, ch_templates, ch_spec, publish_label)
        ch_protenix_pred = PROTENIX_FOLD.out.predictions.map { meta, files -> [meta + [fold_tool: 'protenix'], files] }
        ch_scores = ch_scores.mix(PROTENIX_FOLD.out.tsv)
    }
    if ('af3' in methods) {
        ALPHAFOLD3_FOLD(ch_for_af3, ch_templates, ch_spec, publish_label)
        // AF3 and RF3 share *_seed-S_sample-N_model.cif naming, so tag the tool
        // for ENGENS_CLUSTER's collision-free renaming.
        ch_af3_pred = ALPHAFOLD3_FOLD.out.predictions.map { meta, files -> [meta + [fold_tool: 'af3'], files] }
        ch_scores = ch_scores.mix(ALPHAFOLD3_FOLD.out.tsv)
    }
    if ('openfold3' in methods) {
        OPENFOLD3_FOLD(ch_for_openfold3, ch_templates, ch_spec, publish_label)
        ch_openfold3_pred = OPENFOLD3_FOLD.out.predictions.map { meta, files -> [meta + [fold_tool: 'openfold3'], files] }
        ch_scores = ch_scores.mix(OPENFOLD3_FOLD.out.tsv)
    }
    if ('chai1' in methods) {
        CHAI1_FOLD(ch_for_openfold3, ch_templates, ch_spec, publish_label)
        ch_chai1_pred = CHAI1_FOLD.out.predictions.map { meta, files -> [meta + [fold_tool: 'chai1'], files] }
        ch_scores = ch_scores.mix(CHAI1_FOLD.out.tsv)
        ch_chai1_dropped = CHAI1_FOLD.out.dropped
    }
    if ('esmfold2' in methods) {
        ESMFOLD2_FOLD(ch_for_esmfold2, 'esmfold2', ch_spec, publish_label)
        ch_esmfold2_pred = ESMFOLD2_FOLD.out.predictions.map { meta, files -> [meta + [fold_tool: 'esmfold2'], files] }
        ch_scores = ch_scores.mix(ESMFOLD2_FOLD.out.tsv)
    }
    if ('esmfold2_fast' in methods) {
        ESMFOLD2_FAST_FOLD(ch_for_esmfold2_fast, 'esmfold2_fast', ch_spec, publish_label)
        ch_esmfold2_fast_pred = ESMFOLD2_FAST_FOLD.out.predictions.map { meta, files -> [meta + [fold_tool: 'esmfold2_fast'], files] }
        ch_scores = ch_scores.mix(ESMFOLD2_FAST_FOLD.out.tsv)
    }

    FOLD_MERGE_SCORES(ch_scores.collect(), publish_label)

    def empty_chai_dropped = file("${projectDir}/assets/dummy_files/empty")
    ch_chai_dropped_file = ('chai1' in methods)
        ? ch_chai1_dropped.collectFile(name: 'chai_dropped_merged.txt', newLine: true).ifEmpty(empty_chai_dropped)
        : Channel.value(empty_chai_dropped)
    FOLD_ENTITY_REPORT(ch_spec, methods, publish_label, ch_chai_dropped_file)

    ch_predictions = ch_af2_pred.mix(ch_af2_mono_pred, ch_boltz_pred, ch_rf3_pred, ch_protenix_pred, ch_af3_pred, ch_openfold3_pred, ch_chai1_pred, ch_esmfold2_pred, ch_esmfold2_fast_pred)

    if (!params.skip_engens) {
        ENGENS_CLUSTER(ch_predictions)
    }

    emit:
    scores = FOLD_MERGE_SCORES.out.tsv
    predictions = ch_predictions
    entity_report = FOLD_ENTITY_REPORT.out.report
}
