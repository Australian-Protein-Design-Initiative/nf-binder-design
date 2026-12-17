/*
ROSETTAFOLD3_FOLD: generic RF3 folding for fold.nf, decoupled from the
binder-design-coupled ROSETTAFOLD3 (modules/local/rfd3/rosettafold3.nf).

Monomer inputs (meta.n_chains == 1) use GENERATE_RF3_FOLD_INPUT with the shared
single a3m; multimer inputs (n_chains > 1) use GENERATE_RF3_FOLD_INPUT_COMPLEX
with the per-chain TaxID=-annotated a3m bundle from FOLD_MSA (see
plans/fold-nf-multimer-paired-msa.md). Both feed the same RF3_FOLD predict.
*/

include { GENERATE_RF3_FOLD_INPUT } from '../../modules/local/fold/rf3/generate_rf3_fold_input'
include { GENERATE_RF3_FOLD_INPUT_COMPLEX } from '../../modules/local/fold/rf3/generate_rf3_fold_input_complex'
include { RF3_FOLD } from '../../modules/local/fold/rf3/rf3_fold'
include { FOLD_PARSE_CONFIDENCE } from '../../modules/local/fold/common/fold_parse_confidence'
include { foldNamingFlatSubdir; foldNamingFlatPrefix } from '../../modules/local/fold/common/fold_naming'
include { foldParams } from '../../modules/local/fold/common/fold_params'
include { msaSubsampleCountA3mSequences; msaSubsampleDepthJobs; msaSubsampleDepthTag; msaSubsampleIsEnabled; msaSubsampleStableSeed } from '../../modules/local/fold/common/msa_subsample'

// See boltz_fold.nf - same --n_predictions / --*_batch_size split semantics.
def foldPredictionBatches(batch_size_param, int default_batch, n_predictions) {
    def bs = (batch_size_param != null && !(batch_size_param instanceof Boolean)) \
        ? (batch_size_param as int) : null
    if (n_predictions) {
        def n = n_predictions as int
        def chunk = bs != null ? bs : n
        def n_batches = ((n + chunk - 1).intdiv(chunk)) as int
        return (0..<n_batches).collect { i ->
            def remaining = n - (i * chunk)
            remaining < chunk ? remaining : chunk
        }
    }
    return [bs != null ? bs : default_batch]
}

workflow ROSETTAFOLD3_FOLD {
    take:
    ch_for_rf3 // monomer: tuple(meta, fasta, a3m); multimer: tuple(meta, fasta, [a3m...])
    ch_templates // value: FOLD_TEMPLATES directory (or placeholder)
    ch_spec      // value: REFOLD_SPEC's AF3 JSON, or no_fold_spec.json placeholder
    // publish_label keeps two fold runs that share an output directory apart: the refold
    // folds the complexes and then the binder monomers, and both write their per-engine
    // score table to the same storeDir. Without a label the second overwrites the first,
    // and the merge downstream then sees rows for complexes it never folded.
    publish_label

    main:
    ch_mono = ch_for_rf3.filter { meta, fasta, msa -> (meta.n_chains ?: 1) == 1 }
    ch_multi = ch_for_rf3.filter { meta, fasta, msa -> (meta.n_chains ?: 1) > 1 }
    GENERATE_RF3_FOLD_INPUT(ch_mono, ch_templates, ch_spec)
    GENERATE_RF3_FOLD_INPUT_COMPLEX(ch_multi, ch_templates, ch_spec)
    ch_with_json = GENERATE_RF3_FOLD_INPUT.out.with_json.mix(GENERATE_RF3_FOLD_INPUT_COMPLEX.out.with_json)

    // Via foldParams so a refolding workflow can namespace these away from its own
    // same-named design-time parameters (see modules/local/fold/common/fold_params.nf).
    def batches = foldPredictionBatches(foldParams(params, 'rf3_batch_size'), 5, foldParams(params, 'n_predictions'))
    def rf3_seed = foldParams(params, 'rf3_seed')
    def base_seed = rf3_seed ? (rf3_seed as int) : null

    ch_batched = ch_with_json.flatMap { meta, fasta, a3m, json, rf3_templates ->
        def n_seq = msaSubsampleIsEnabled(foldParams(params, 'msa_subsample')) \
            ? msaSubsampleCountA3mSequences(a3m) : null
        def depth_jobs = msaSubsampleDepthJobs(
            foldParams(params, 'msa_subsample'), foldParams(params, 'msa_subsample_include_full'), n_seq
        )
        def namespaced = batches.size() > 1 || depth_jobs.size() > 1
        def jobs = []
        batches.withIndex().each { n_samples, i ->
            depth_jobs.each { depth ->
                def m = meta + [
                    fold_batch: i + 1,
                    fold_batch_size: n_samples,
                    fold_namespaced: namespaced,
                ]
                if (base_seed != null) {
                    m = m + [rf3_seed: base_seed + i]
                }
                if (depth != null) {
                    def s = msaSubsampleStableSeed(meta.id.toString(), i + 1, depth[0], depth[1])
                    m = m + [
                        msa_max_seq: depth[0],
                        msa_max_extra_seq: depth[1],
                        msa_subsample_seed: s,
                        msa_depth_tag: msaSubsampleDepthTag(depth[0], depth[1]),
                    ]
                }
                else if (msaSubsampleIsEnabled(foldParams(params, 'msa_subsample'))) {
                    m = m + [msa_depth_tag: 'full']
                }
                jobs << [m, fasta, a3m, json, rf3_templates]
            }
        }
        jobs
    }

    RF3_FOLD(ch_batched)

    // One score row per diffusion sample. RF3 also writes a top-level
    // best-model *_summary_confidences.json with no sample index - skip it (it
    // isn't gathered into fold/predictions/). model/struct/predictions_file are
    // derived from the summary filename; predictions_file uses the same
    // foldNamingFlatPrefix as the module's flat-gather saveAs. ipSAE needs the
    // sibling full *_confidences.json and *_model.cif.
    // When a sample's PAE JSON or mmCIF is missing (e.g. a prediction job was
    // interrupted mid-write) ipSAE is skipped -- but FOLD_PARSE_CONFIDENCE still
    // declares three separate path inputs, so they must be three DISTINCT file
    // names or Nextflow aborts the whole run with "input file name collision".
    // Passing the summary JSON in all three slots (the old behaviour) crashed the
    // pipeline on the first incomplete sample.
    def no_ipsae_pae = file("${projectDir}/assets/dummy_files/no_ipsae_pae.json")
    def no_ipsae_struct = file("${projectDir}/assets/dummy_files/no_ipsae_structure.cif")

    ch_conf = RF3_FOLD.out.predictions.flatMap { meta, files ->
        def all = files instanceof List ? files : [files]
        def byName = [:]
        all.each { f -> byName[f.name] = f }
        all.findAll { it.name ==~ /.*_seed-\d+_sample-\d+_summary_confidences\.json/ }
            .collect { j ->
                def mm = (j.name =~ /_(seed-\d+_sample-\d+)_summary_confidences\.json$/)
                def model = mm ? mm[0][1] : j.baseName
                def stem = j.name.replaceFirst(/_summary_confidences\.json$/, '')
                def struct = "${stem}_model.cif"
                def paeName = "${stem}_confidences.json"
                def pae = byName[paeName]
                def cif = byName[struct]
                def doIpsae = (pae != null && cif != null)
                def pred = "${foldNamingFlatSubdir(meta)}${foldNamingFlatPrefix('rf3', meta)}${struct}"
                [meta, 'rf3', model, struct, pred, j, doIpsae ? pae : no_ipsae_pae, doIpsae ? cif : no_ipsae_struct, doIpsae]
            }
    }
    FOLD_PARSE_CONFIDENCE(ch_conf)
    ch_tsv = FOLD_PARSE_CONFIDENCE.out.collectFile(
        name: "${publish_label ? publish_label + '_' : ''}rf3_fold_scores.tsv",
        storeDir: "${params.outdir}/${params.fold_publish_dir ?: 'fold'}/rf3",
        keepHeader: true,
        skip: 1,
    )

    emit:
    predictions = RF3_FOLD.out.predictions
    confidence_json = RF3_FOLD.out.confidence_json
    tsv = ch_tsv
}
