/*
FOLD: shared multi-method structure folding for --method fold.

Runs FOLD_MSA then FOLD_PREDICT. Used by workflows/fold.nf; fold_pulldown
builds its own MSA channel and calls FOLD_PREDICT directly.
*/

include { FOLD_MSA } from './fold_msa'
include { FOLD_PREDICT } from './fold_predict'
include { FOLD_TEMPLATES } from './fold_templates'
include { msaSubsampleIsEnabled } from '../../modules/local/fold/common/msa_subsample'
include { foldParams } from '../../modules/local/fold/common/fold_params'

workflow FOLD {
    take:
    ch_input      // tuple(meta, fasta)
    methods       // List<String>
    msa_method    // 'jackhmmer_af2' | 'mmseqs2_colabfold'
    publish_label // String: prefix for the merged scores file ('' for the only fold run)
    single_sequence // Boolean: fold from sequence alone, with no MSA search
    // value: the assembly's non-polymer entities, bonds and nucleic acid chains as an
    // AF3 JSON, or assets/dummy_files/no_fold_spec.json when there is nothing to overlay.
    ch_spec

    main:
    FOLD_MSA(ch_input, methods, msa_method, single_sequence)
    FOLD_TEMPLATES(ch_input.map { _meta, fasta -> fasta })

    def a3m_stub = file("${projectDir}/assets/dummy_files/empty")
    if (('af2' in methods) || ('af2_mono' in methods)) {
        if (msaSubsampleIsEnabled(foldParams(params, 'msa_subsample'))) {
            ch_af2_in = FOLD_MSA.out.af2_msas
                .join(FOLD_MSA.out.a3m.map { meta, fasta, a3m -> [meta, a3m] })
                .map { meta, fasta, msas, a3m -> [meta, fasta, msas, a3m] }
        }
        else {
            ch_af2_in = FOLD_MSA.out.af2_msas.map { meta, fasta, msas -> [meta, fasta, msas, a3m_stub] }
        }
    }
    else {
        ch_af2_in = Channel.empty()
    }

    FOLD_PREDICT(
        ch_af2_in,
        FOLD_MSA.out.for_boltz,
        FOLD_MSA.out.for_rf3,
        FOLD_MSA.out.for_protenix,
        FOLD_MSA.out.for_af3,
        FOLD_MSA.out.for_openfold3,
        FOLD_MSA.out.for_esmfold2,
        FOLD_MSA.out.for_esmfold2_fast,
        FOLD_TEMPLATES.out.templates,
        methods,
        publish_label,
        ch_spec,
    )

    emit:
    scores = FOLD_PREDICT.out.scores
    predictions = FOLD_PREDICT.out.predictions
    entity_report = FOLD_PREDICT.out.entity_report
}
