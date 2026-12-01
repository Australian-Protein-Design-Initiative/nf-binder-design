/*
INVERSE_FOLD: reusable inverse-folding subworkflow.

Takes a channel of structures and a caller-resolved variant list, fans out
(structure x engine x variant), adapts each engine's outputs into fold-ready
FASTAs plus a common-schema scores TSV, and resolves binder/target metadata
for downstream refolding.

Intentionally params-free: every knob arrives via `variants` and the explicit
`take:` arguments so composing workflows (e.g. backbone generators or tests)
can drive this subworkflow without --method inverse_fold.
*/

include { PROTEINMPNN } from '../../modules/local/inverse_fold/proteinmpnn'
include { PROTEINMPNN_TO_FOLD_INPUTS } from '../../modules/local/inverse_fold/proteinmpnn_to_fold_inputs'
include { RFD4_PREPARE_INVERSE_FOLD } from '../../modules/local/inverse_fold/rfd4_prepare_inverse_fold'
include { RFD4_INVERSE_FOLD } from '../../modules/local/inverse_fold/rfd4_inverse_fold'
include { RFD4_TO_FOLD_INPUTS } from '../../modules/local/inverse_fold/rfd4_to_fold_inputs'
include { INVERSE_FOLD_SCORES } from '../../modules/local/inverse_fold/inverse_fold_scores'
include { inverseFoldPrepareVariants } from '../../modules/local/inverse_fold/inverse_fold_utils'

workflow INVERSE_FOLD {
    take:
    ch_structures   // tuple(meta, pdb) - meta.id is the source structure id
    variants        // List<Map> - one entry per (engine, variant)
    binder_chain    // String or false - override binder chain; false = from design spec
    target_chain    // String or false - override target chain; false = remaining chain
    target_id       // String - FASTA header id for the target chain in binder mode
    publish_label   // String - output namespace, '' for default 'inverse-fold'

    main:
    def publish_base = (publish_label && publish_label.toString().trim())
        ? publish_label.toString().trim()
        : 'inverse-fold'
    def resolved_target_id = (target_id && target_id.toString().trim())
        ? target_id.toString().trim()
        : 'target'

    def prepared_variants = inverseFoldPrepareVariants(variants, publish_base)

    def empty_stub = file("${projectDir}/assets/dummy_files/empty")

    ch_structures_checked = ch_structures
        .ifEmpty { error('INVERSE_FOLD: no input structures provided') }
        .map { meta, pdb ->
            def sid = meta.id?.toString() ?: ''
            if (!sid) {
                error("INVERSE_FOLD: input structure '${pdb}' is missing meta.id")
            }
            if (sid.contains('_and_')) {
                error(
                    "INVERSE_FOLD: input structure id '${sid}' contains '_and_', which is " +
                    'reserved as the pulldown pair separator - rename the input file'
                )
            }
            tuple(meta + [id: sid, source_pdb: pdb], pdb)
        }

    ch_jobs = ch_structures_checked.combine(Channel.fromList(prepared_variants))

    ch_by_engine = ch_jobs.branch { _meta, _pdb, v ->
        proteinmpnn: v.engine == 'proteinmpnn'
        rfd4_proteina: v.engine == 'rfd4_proteina'
    }

    // --- ProteinMPNN engine ---
    ch_pmpnn_in = ch_by_engine.proteinmpnn.map { meta, pdb, v ->
        def job_meta = meta + [
            engine        : v.engine,
            code          : v.code,
            variant       : v.variant,
            model_name    : v.model_name ?: 'v_48_020',
            checkpoint    : v.checkpoint ?: "/weights/ProteinMPNN/${v.model_name ?: 'v_48_020'}.pt",
            shadow_install: v.shadow_install == true,
            publish_subdir: v.publish_subdir,
            include_native: v.include_native == true,
        ]
        def ext_weights = v.external_weights ? file(v.external_weights.toString(), checkIfExists: true) : empty_stub
        def res_specs = v.res_specs_json ? file(v.res_specs_json.toString(), checkIfExists: true) : empty_stub
        def j_flags = v.json_flags ? file(v.json_flags.toString(), checkIfExists: true) : empty_stub
        def m_flags = v.mpnn_flags ? file(v.mpnn_flags.toString(), checkIfExists: true) : empty_stub
        def b_aa = v.bias_aa_dict ? file(v.bias_aa_dict.toString(), checkIfExists: true) : empty_stub
        def b_res = v.bias_by_res_dict ? file(v.bias_by_res_dict.toString(), checkIfExists: true) : empty_stub
        tuple(
            job_meta,
            pdb,
            ext_weights,
            res_specs,
            j_flags,
            m_flags,
            b_aa,
            b_res,
            v.json_args != null ? v.json_args.toString() : '',
            v.mpnn_args != null ? v.mpnn_args.toString() : '',
            v.design_chains != null ? v.design_chains.toString() : '',
            v.probs_cmap ? v.probs_cmap.toString() : 'Reds',
        )
    }

    PROTEINMPNN(ch_pmpnn_in)

    PROTEINMPNN_TO_FOLD_INPUTS(
        PROTEINMPNN.out.designed,
        binder_chain ?: false,
        target_chain ?: false,
        resolved_target_id,
    )

    // --- RFD4-Proteina engine ---
    // generation=inverse_folding holds the backbone fixed and resamples sequence, so
    // the designs come back as structures and the sequences are read out of them.
    ch_rfd4_in = ch_by_engine.rfd4_proteina.map { meta, pdb, v ->
        def job_meta = meta + [
            engine        : v.engine,
            code          : v.code,
            variant       : v.variant,
            checkpoint    : v.checkpoint ?: '',
            publish_subdir: v.publish_subdir,
            include_native: v.include_native == true,
            design_chains : v.design_chains != null ? v.design_chains.toString() : '',
            omit_cys      : v.omit_cys == true,
            n_designs     : (v.n_designs ?: 1) as int,
            batch_size    : (v.batch_size ?: 1) as int,
            seed          : (v.seed ?: 0) as int,
            hydra_args    : v.hydra_args != null ? v.hydra_args.toString() : '',
        ]
        tuple(job_meta, pdb)
    }

    RFD4_PREPARE_INVERSE_FOLD(ch_rfd4_in)
    RFD4_INVERSE_FOLD(RFD4_PREPARE_INVERSE_FOLD.out.spec)

    RFD4_TO_FOLD_INPUTS(
        RFD4_INVERSE_FOLD.out.designs.map { meta, designs -> tuple(meta, designs, meta.source_pdb) },
        binder_chain ?: false,
        target_chain ?: false,
        resolved_target_id,
    )

    // Both engines emit the same bundles, so everything below is engine-agnostic.
    ch_complex_bundle = PROTEINMPNN_TO_FOLD_INPUTS.out.complex_bundle
        .mix(RFD4_TO_FOLD_INPUTS.out.complex_bundle)
    ch_binder_bundle = PROTEINMPNN_TO_FOLD_INPUTS.out.binder_bundle
        .mix(RFD4_TO_FOLD_INPUTS.out.binder_bundle)
    ch_target_bundle = PROTEINMPNN_TO_FOLD_INPUTS.out.target_bundle
        .mix(RFD4_TO_FOLD_INPUTS.out.target_bundle)

    // Populate design-level meta from manifest.json emitted by the adapter
    // (a Nextflow process cannot mutate val(meta) in place).
    ch_sequences = ch_complex_bundle.flatMap { meta, fastas, manifest_file ->
        def manifest = new groovy.json.JsonSlurper().parseText(manifest_file.text)
        def files = (fastas instanceof List) ? fastas : [fastas]
        files.sort { it.name }.collect { f ->
            def did = f.baseName
            def entry = manifest.designs[did] ?: [:]
            def is_native = entry.is_native == true
            def design_meta = [
                id              : did,
                source_structure: meta.id,
                source_pdb      : meta.source_pdb,
                engine          : is_native ? '' : meta.engine,
                variant         : is_native ? 'native' : meta.variant,
                checkpoint      : is_native ? '' : meta.checkpoint,
                n_chains        : (entry.n_chains ?: 1) as int,
                seq             : entry.seq?.toString() ?: '',
                binder_chain    : entry.binder_chain?.toString() ?: '',
                target_chain    : entry.target_chain?.toString() ?: '',
                refold_mode     : entry.refold_mode?.toString() ?: 'whole',
            ]
            tuple(design_meta, f)
        }
    }

    ch_binders = ch_binder_bundle.flatMap { meta, fastas, manifest_file ->
        def manifest = new groovy.json.JsonSlurper().parseText(manifest_file.text)
        def files = (fastas instanceof List) ? fastas : [fastas]
        files.sort { it.name }.collect { f ->
            def did = f.baseName
            def entry = manifest.designs[did] ?: [:]
            def is_native = entry.is_native == true
            def binder_meta = [
                id              : did,
                source_structure: meta.id,
                source_pdb      : meta.source_pdb,
                engine          : is_native ? '' : meta.engine,
                variant         : is_native ? 'native' : meta.variant,
                checkpoint      : is_native ? '' : meta.checkpoint,
                seq             : entry.seq?.toString() ?: '',
                binder_chain    : entry.binder_chain?.toString() ?: '',
                target_chain    : entry.target_chain?.toString() ?: '',
                refold_mode     : 'binder',
            ]
            tuple(binder_meta, f)
        }
    }

    // Collapse per-task target FASTAs into one shared target for FOLD_PULLDOWN_CORE,
    // verifying that every binder-mode input structure agrees on the target sequence.
    ch_target = ch_target_bundle
        .map { meta, target_fasta, manifest_file ->
            def manifest = new groovy.json.JsonSlurper().parseText(manifest_file.text)
            tuple(meta.id.toString(), manifest.target?.id?.toString() ?: resolved_target_id, manifest.target?.seq?.toString() ?: '', target_fasta)
        }
        .collect(flat: false)
        .map { entries ->
            def sorted_entries = (entries as List).sort { a, b -> a[0] <=> b[0] }
            def by_seq = [:].withDefault { [] }
            sorted_entries.each { e ->
                by_seq[e[2]] << e[0]
            }
            if (by_seq.size() > 1) {
                def details = by_seq.collect { seq, structs ->
                    "${structs.unique().join(', ')} (len=${seq.length()})"
                }.join('; ')
                error(
                    'INVERSE_FOLD: binder mode requires all input structures to share one target ' +
                    "sequence, but differing target sequences were found across structures: ${details}. " +
                    'Run structures with different targets separately.'
                )
            }
            def first = sorted_entries[0]
            tuple([id: first[1], seq: first[2]], first[3])
        }

    ch_score_tables = PROTEINMPNN_TO_FOLD_INPUTS.out.scores.mix(RFD4_TO_FOLD_INPUTS.out.scores)
    INVERSE_FOLD_SCORES(ch_score_tables.collect(sort: true), publish_base)

    emit:
    sequences = ch_sequences
    binders   = ch_binders
    target    = ch_target
    scores    = INVERSE_FOLD_SCORES.out.scores
    raw       = PROTEINMPNN.out.raw.mix(RFD4_INVERSE_FOLD.out.designs)
}
