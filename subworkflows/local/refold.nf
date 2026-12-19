/*
REFOLD: score binder designs by folding them again, with any engine.

Refolding is not a Boltz feature. A design is scored by folding its binder sequence
against its target with a chosen predictor and asking the same questions whichever
predictor that is: how confident is the interface, did the binder come back where it
was designed to sit, does it hold its fold on its own, and what does the interface
look like once rebuilt. This subworkflow is the single path for all of that, and
`--refold_with` is the single parameter that chooses the engines.

It replaces the pair of paths that came before: BOLTZ_REFOLD_CORE, which folded and
compared inside one Boltz-specific process, and REFOLD_ORACLES, which folded with any
engine but only reported confidence. Nothing here is specific to one design method,
so every design workflow can use it: it takes designs as tuple(meta, structure, scores)
and gives back one row per design.

Refolding is the held-out second opinion, not a workflow's only cofold. Each design
has already been folded once by the pipeline's own predictor - AF2 initial guess in
rfd and rfd_partial, RF3 in rfd3, BindCraft's and Germinal's own AF2 passes - and the
scores from that pass ride along with each design so that SELECT_FOR_REFOLD can choose
which of them are worth the second, more expensive look.

The pieces:

  SELECT_FOR_REFOLD       which designs are worth refolding, from the first cofold
  REFOLD_PREPARE_INPUTS   target and binder sequences, read out of the designs
  FOLD_PULLDOWN_CORE      fold every (target, binder) pair with every engine
  FOLD (monomer)          fold each binder on its own with the same engines
  REFOLD_COMPARE_COMPLEX  RMSD of the refolded complex against the design
  REFOLD_COMPARE_MONOMER  RMSD of the lone binder against design and complex
  BINDCRAFT_SCORING       interface metrics on the refolded complex
  REFOLD_SCORES_WIDE      all of it pivoted to one row per design
  REFOLD_SAMPLE_SCORES    the same, unreduced: one row per sample

Parameters are NOT declared here: Nextflow does not evaluate top-level `params.x = ...`
statements in an included script. They live in conf/refold.config (the --refold_* knobs,
for every entrypoint) and conf/refold_fold_stack.config (the fold stack this drives, for
the design workflows only). A workflow adopting this subworkflow declares just two of
its own, --refold_publish_dir and --fold_publish_dir, which name a different directory
in each, and calls checkRefoldParamRenames / refoldEngines / refoldSelection from
modules/local/common/refold_select_utils.nf to read the rest.
*/

include { FOLD_PULLDOWN_CORE } from './fold_pulldown_core'
include { FOLD as FOLD_BINDER_MONOMER } from './fold'
include { SELECT_FOR_REFOLD } from './refold_select'
include { REFOLD_PREPARE_INPUTS } from '../../modules/local/refold/refold_prepare_inputs'
include { REFOLD_SPEC } from '../../modules/local/refold/refold_spec'
include { FOLD_STRUCTURE_TO_FASTA } from '../../modules/local/fold/common/fold_structure_to_fasta'
include { COMPARE_TO_REFERENCE } from './compare_to_reference'
include { REFOLD_COMPARE_MONOMER } from '../../modules/local/refold/refold_compare_monomer'
include { REFOLD_STRUCTURE_TO_PDB } from '../../modules/local/refold/refold_structure_to_pdb'
include { BINDCRAFT_SCORING as BINDCRAFT_SCORING_REFOLD } from '../../modules/local/rfd/bindcraft_scoring'
include { REFOLD_SCORES_WIDE } from '../../modules/local/refold/refold_scores_wide'
include { REFOLD_SAMPLE_SCORES } from '../../modules/local/refold/refold_sample_scores'
include { foldNamingTaskSamples } from '../../modules/local/fold/common/fold_naming'

include { foldParams } from '../../modules/local/fold/common/fold_params'
include { foldSpecEngines; foldSpecMapChains } from '../../modules/local/fold/common/fold_spec_entities'

// The FOLD_PREDICT engines that read REFOLD_SPEC's folding spec, and so fold the
// target's non-polymer entities and DNA/RNA chains (and bonds for engines that take them).
// openfold3 accepts DNA, RNA, modifications and single-CCD ligands via the spec, but
// cannot represent multi-CCD entities (e.g. glycans) or covalent ligand bonds;
// REFOLD_PREPARE_INPUTS inspects refold_spec.json when openfold3 is selected and
// gates it specifically on those unsupported features.
// chai1 and boltz carry the whole spec, but each has to translate it into its own
// input format rather than reading the AF3 JSON: make_chai1_input.py writes Chai-1's
// typed FASTA records and bond restraints, make_boltz_complex_yaml.py writes Boltz's
// ligand entries and bond constraints. Each raises on what it cannot express, so
// their narrower limits surface there rather than in --spec-limited-engines.
// foldSpecEngines() is shared with --method fold - see fold_spec_entities.nf.

workflow REFOLD {

    take:
    ch_designs      // tuple(meta, structure, Map scores): designs and their first-cofold scores
    binder_chains   // List<String>: binder chain ids in the design
    target_chains   // List<String>: target chain ids in the design
    selection       // Map: [filter: String, sort_by: String, max: Integer] - see SELECT_FOR_REFOLD
    engines         // List<String>: FOLD_PREDICT method names
    msa_method      // 'jackhmmer_af2' | 'mmseqs2_colabfold'
    ch_default_bonds_from // value: default input structure for _struct_conn bond inheritance, or no_refold_bonds.cif

    main:

    SELECT_FOR_REFOLD(
        ch_designs,
        selection.filter,
        selection.sort_by,
        selection.max,
        params.refold_publish_dir ?: 'refold',
    )
    ch_selected = SELECT_FOR_REFOLD.out.selected

    // One task for the whole set: the target is read once and every binder sequence
    // comes out of the same pass, which also makes the "do the designs agree on the
    // target" check possible at all.
    // Ids and structures as two lists built from one collect, so they stay in step:
    // the process links each structure under its design id, because a workflow's own
    // filenames are not always distinct (RF3 writes every design to model.cif).
    ch_refold_inputs = ch_selected
        .collect(flat: false)
        .map { entries ->
            tuple(
                entries.collect { entry -> entry[1] },
                entries.collect { entry -> entry[0].id.toString() },
            )
        }

    def target_struct_file = params.refold_target_structure ? file(params.refold_target_structure, checkIfExists: true) : null
    if (target_struct_file != null) {
        if ((target_struct_file instanceof List) || target_struct_file.isDirectory()) {
            error("refold: --refold_target_structure must point to a single mmCIF file, got: ${params.refold_target_structure}")
        }
        if (!(target_struct_file.name.toLowerCase() ==~ /.*\.(cif|mmcif)(\.gz)?$/)) {
            error("refold: --refold_target_structure requires an mmCIF file (PDB and BinaryCIF are not supported), got: ${params.refold_target_structure}")
        }
        if (params.refold_target_fasta) {
            error("refold: --refold_target_structure and --refold_target_fasta are mutually exclusive")
        }
        if (params.refold_bonds_from) {
            error("refold: --refold_target_structure and --refold_bonds_from are mutually exclusive")
        }
    }

    def no_bonds_file = file("${projectDir}/assets/dummy_files/no_refold_bonds.cif")
    def explicit_bf = params.refold_bonds_from ? file(params.refold_bonds_from, checkIfExists: true) : null
    if (explicit_bf != null) {
        if ((explicit_bf instanceof List) || explicit_bf.isDirectory()) {
            error("refold: --refold_bonds_from must point to a single structure file, got: ${params.refold_bonds_from}")
        }
        if (!(explicit_bf.name.toLowerCase() ==~ /.*\.(cif|mmcif)(\.gz)?$/)) {
            error("refold: --refold_bonds_from requires an mmCIF file (PDB has no _struct_conn and BinaryCIF is not supported), got: ${params.refold_bonds_from}")
        }
    }
    def raw_fallback_bf = (explicit_bf == null && params.containsKey('input_pdb') && params.input_pdb)
        ? file(params.input_pdb, checkIfExists: true)
        : null
    def fallback_bf = (raw_fallback_bf != null && !(raw_fallback_bf instanceof List) && !raw_fallback_bf.isDirectory())
        ? raw_fallback_bf
        : null
    def ch_bonds_from = explicit_bf != null
        ? Channel.value(explicit_bf)
        : ch_default_bonds_from.map { f ->
            (f.name == 'no_refold_bonds.cif' && fallback_bf != null) ? fallback_bf : f
        }

    ch_target_fasta = Channel.value(file("${projectDir}/assets/dummy_files/no_refold_target.fasta"))
    ch_spec_plan = Channel.empty()
    if (target_struct_file != null) {
        FOLD_STRUCTURE_TO_FASTA(Channel.value(target_struct_file))
        ch_target_fasta = FOLD_STRUCTURE_TO_FASTA.out.fasta
        ch_spec_plan = Channel.value([target_struct_file, no_bonds_file, 'replacement'])
    }
    else {
        ch_target_fasta = params.refold_target_fasta
            ? Channel.value(file(params.refold_target_fasta, checkIfExists: true))
            : Channel.value(file("${projectDir}/assets/dummy_files/no_refold_target.fasta"))
        // flatMap returns a queue channel that closes cleanly when all designs are PDB
        // and no mmCIF original target exists.
        ch_spec_plan = ch_refold_inputs
            .combine(ch_bonds_from)
            .flatMap { structures, _ids, bf ->
                def bf_is_cif = bf.name != 'no_refold_bonds.cif' && (bf.name.toLowerCase() ==~ /.*\.(cif|mmcif)(\.gz)?$/)
                if (bf_is_cif) {
                    return [[structures[0], bf, 'original_target']]
                }
                def d = structures.find { it.name.toLowerCase() ==~ /.*\.(cif|mmcif)(\.gz)?$/ }
                d != null ? [[d, bf, 'design']] : []
            }
    }

    REFOLD_SPEC(
        ch_spec_plan.map { entry -> entry[0] },
        ch_spec_plan.map { entry -> entry[1] },
        params.refold_publish_dir ?: 'refold',
        'refold',
        target_struct_file != null ? '' : binder_chains.join(','),
        params.refold_drop_unsupported_entities ? 'drop' : 'error',
        target_struct_file != null ? '' : target_chains.join(','),
        ch_spec_plan.map { entry -> entry[2] },
    )

    // A value channel, two ways: .first() so the one spec broadcasts to every fold task
    // rather than being consumed by the first, and .ifEmpty so a run whose designs are
    // PDBs with no mmCIF target still folds, with nothing to overlay.
    def no_spec_placeholder = file("${projectDir}/assets/dummy_files/no_fold_spec.json")
    ch_fold_spec = REFOLD_SPEC.out.spec
        .ifEmpty(no_spec_placeholder)
        .first()
    ch_spec_chain_map = REFOLD_SPEC.out.chain_map
        .ifEmpty(no_spec_placeholder)
        .first()
    ch_spec_source_report = REFOLD_SPEC.out.source_report
        .ifEmpty(no_spec_placeholder)
        .first()

    REFOLD_PREPARE_INPUTS(
        ch_refold_inputs.map { structures, _ids -> structures },
        ch_refold_inputs.map { _structures, ids -> ids },
        binder_chains,
        target_chains,
        params.refold_target_id,
        ch_target_fasta,
        engines.findAll { !(it in foldSpecEngines()) },
        ch_fold_spec,
        engines.findAll { it == 'openfold3' },
        ch_spec_chain_map,
        target_struct_file != null,
    )

    // The design chains that actually made it into targets.fasta, in record order.
    // A non-polymer chain (a glycan) has no sequence and is not in there, so the
    // comparisons below must superimpose on these rather than on the chains the
    // caller asked for - see REFOLD_PREPARE_INPUTS.
    ch_folded_target_chains = REFOLD_PREPARE_INPUTS.out.target_chains
        .splitCsv(sep: '\t', header: true)
        .map { row -> row.design_chain }
        .collect()

    // Re-read the FASTAs as (meta, file) pairs, the shape FOLD_PULLDOWN_CORE takes.
    // This mirrors how --method fold_pulldown reads --targets and --binders, except
    // that every record of targets.fasta is one chain of a SINGLE target assembly,
    // not a target of its own: a refold folds one complex, however many chains it has.
    ch_targets = REFOLD_PREPARE_INPUTS.out.targets
        .splitFasta(record: [id: true, seqString: true])
        .map { record -> [record.id, record.seqString] }
        .collect(flat: false)
        // Wrapped before combine(): combine concatenates tuples, so a bare list of
        // records would arrive as one argument per record instead of one list.
        .map { records -> [records] }
        .combine(REFOLD_PREPARE_INPUTS.out.targets)
        .combine(ch_spec_chain_map)
        .combine(ch_spec_source_report)
        .map { records, fasta, chain_map_file, source_report_file ->
            def src_type = (source_report_file.name == 'no_fold_spec.json')
                ? 'design'
                : (new groovy.json.JsonSlurper().parseText(source_report_file.text)?.target_source ?: 'design')
            def spec_binders = (src_type in ['original_target', 'replacement'])
                ? []
                : foldSpecMapChains(chain_map_file, binder_chains)
            [
                [
                    id: params.refold_target_id,
                    seqs: records.collect { r -> r[1] },
                    chain_names: records.collect { r -> r[0] },
                    spec_binder_chains: spec_binders,
                    // The co-folded complexes go in their own predictions/ subdir,
                    // keeping them apart from the binder folded on its own below.
                    fold_predictions_subdir: 'complex',
                ],
                fasta,
            ]
        }

    // One entry per DESIGN, not per record: a multi-chain designed binder writes one
    // record per chain and all of them are chains of the same binder assembly. Each
    // design's own FASTA carries its chains in design order, which is the only thing
    // that decides their chain lettering in the folded complex.
    ch_binders = REFOLD_PREPARE_INPUTS.out.binder_fastas
        .flatten()
        .map { fasta ->
            def records = fasta.splitFasta(record: [id: true, seqString: true])
            [
                [
                    id: fasta.baseName,
                    seqs: records.collect { r -> r.seqString },
                    chain_names: records.collect { r -> r.id.toString() },
                    // Kept so anything still reading meta.seq sees what it always did
                    // for the single-chain binder every current design has.
                    seq: records[0].seqString,
                ],
                fasta,
            ]
        }

    FOLD_PULLDOWN_CORE(
        ch_targets,
        ch_binders,
        engines,
        msa_method,
        // Query FASTAs for --templates matching; binders only with --binder_templates,
        // as in --method fold_pulldown.
        foldParams(params, 'binder_templates')
            ? REFOLD_PREPARE_INPUTS.out.targets.mix(REFOLD_PREPARE_INPUTS.out.binders)
            : REFOLD_PREPARE_INPUTS.out.targets,
        // The designed assembly's non-polymer entities, bonds and modifications, for
        // the engines that can fold them. The spec is in the design's chain lettering
        // and the pair FASTA in positional lettering; bin/fold/fold_spec.py joins the
        // two by sequence. Engines that cannot carry any of it ignore the file.
        ch_fold_spec,
    )

    // Model expansion, the prediction-to-design join and the comparison itself are
    // shared with fold_pulldown's --complex_structures path; see COMPARE_TO_REFERENCE.
    COMPARE_TO_REFERENCE(
        FOLD_PULLDOWN_CORE.out.predictions,
        ch_selected
            .combine(ch_folded_target_chains.map { chains -> [chains] })
            .map { meta, structure, folded_target_chains ->
                tuple(meta.id.toString(), structure, binder_chains, folded_target_chains)
            },
        params.refold_publish_dir ?: 'refold',
        'refold_rmsd.tsv',
        false,
    )

    ch_complex_models = COMPARE_TO_REFERENCE.out.models
    ch_design_by_id = ch_selected.map { meta, structure -> tuple(meta.id.toString(), structure) }
    ch_rmsd_tables = COMPARE_TO_REFERENCE.out.table

    // --- interface scores on the refolded complex ---
    ch_interface_scores = Channel.empty()
    if (params.refold_interface_scoring) {
        // BindCraft reads PDB only, and most engines write mmCIF. Every sample is
        // converted and scored, so the interface metrics exist for each of them in
        // refold_sample_scores.tsv; the wide table then reports the selected one.
        REFOLD_STRUCTURE_TO_PDB(ch_complex_models.map { meta, models -> tuple(meta, models.first()) })

        ch_pred_binder_chain = ch_complex_models
            .map { meta, _models -> (meta.pred_binder_chains ?: ['B']).join(',') }
            .first()

        BINDCRAFT_SCORING_REFOLD(
            REFOLD_STRUCTURE_TO_PDB.out.pdb.map { _meta, pdb -> pdb },
            // The binder in the refolded complex, not in the design: passing the design's
            // chain id here is what made the old Boltz path score the target as if it
            // were the binder whenever the two differed.
            ch_pred_binder_chain,
            'default_4stage_multimer',
            "${params.refold_publish_dir ?: 'refold'}/interface_scores",
        )

        ch_interface_scores = BINDCRAFT_SCORING_REFOLD.out.scores.collectFile(
            name: 'refold_interface_scores.tsv',
            storeDir: "${params.outdir}/${params.refold_publish_dir ?: 'refold'}",
            keepHeader: true,
            skip: 1,
        )
    }

    // --- the binder on its own ---
    ch_monomer_rmsd = Channel.empty()
    if (params.refold_binder_monomer) {
        FOLD_BINDER_MONOMER(
            // n_chains from the assembly: a single-chain binder folds as a monomer, as
            // it always has, and a multi-chain designed binder folds as the complex it
            // is - on its own, without the target. FOLD_MSA routes on this.
            ch_binders.map { meta, fasta ->
                tuple(meta + [n_chains: meta.seqs.size(), fold_predictions_subdir: 'monomer'], fasta)
            },
            engines,
            msa_method,
            'monomer',
            // No MSA for the lone binder, matching how the complex refold treats the
            // binder chain and how the Boltz monomer refold did it before: a de novo
            // binder has no homologs to find.
            params.refold_monomer_single_sequence,
            // The spec describes the whole designed assembly, and this folds the binder
            // without its target, so there is nothing in it that belongs here.
            Channel.value(file("${projectDir}/assets/dummy_files/no_fold_spec.json")),
        )

        ch_monomer_models = FOLD_BINDER_MONOMER.out.predictions
            .flatMap { meta, files ->
                foldNamingTaskSamples(meta, files, foldParams(params, 'af2_no_relax')).collect { s ->
                    tuple(
                        [
                            id: meta.id,
                            fold_tool: meta.fold_tool,
                            fold_batch: meta.fold_batch ?: 1,
                            fold_sample: s.sample,
                        ],
                        [s.model],
                    )
                }
            }

        // Key on (design, engine, batch, sample): a monomer is only comparable with the
        // complex the same engine built, and the batch and sample keep the comparison
        // one-to-one. The monomer and the complex folds run the same batching and the
        // same seeds, so a sample label matches its counterpart. Without this every
        // monomer sample would pair with every complex sample, giving a grid of N x N
        // comparisons rather than N.
        ch_monomer_in = ch_monomer_models
            .map { meta, models -> tuple(refoldSampleKey(meta), meta, models) }
            .combine(
                ch_complex_models.map { meta, models ->
                    tuple(refoldSampleKey(meta), models.first(), meta.pred_binder_chains ?: ['B'])
                },
                by: 0,
            )
            .map { key, meta, monomers, complex_model, complex_pred_binder_chains ->
                tuple(key[0], meta + [pred_binder_chains: complex_pred_binder_chains], monomers, complex_model)
            }
            .combine(ch_design_by_id, by: 0)
            .map { _id, meta, monomers, complex_model, design ->
                tuple(meta, design, complex_model, monomers)
            }

        REFOLD_COMPARE_MONOMER(
            ch_monomer_in,
            binder_chains,
            params.refold_monomer_chain,
        )

        ch_monomer_rmsd = REFOLD_COMPARE_MONOMER.out.rmsd
            .map { _meta, tsv -> tsv }
            .collectFile(
                name: 'refold_monomer_rmsd.tsv',
                storeDir: "${params.outdir}/${params.refold_publish_dir ?: 'refold'}",
                keepHeader: true,
                skip: 1,
            )
    }

    def empty_table = file("${projectDir}/assets/dummy_files/empty")

    // Collected once and fed to both tables: the wide one reduces each design's
    // samples to a single row, the sample one keeps them all.
    // sort: true because mix() emits in arrival order, which decides the column order
    // of both tables. Without it the published columns shuffle between runs depending
    // on which collectFile finished first.
    ch_long_tables = ch_rmsd_tables.mix(ch_monomer_rmsd).collect(sort: true).ifEmpty([empty_table])
    ch_interface_collected = ch_interface_scores.collect().ifEmpty([empty_table])

    REFOLD_SAMPLE_SCORES(
        FOLD_PULLDOWN_CORE.out.scores,
        ch_long_tables,
        ch_interface_collected,
    )

    // The sample table comes first: the wide table reads it to decide which sample
    // each design's structural columns describe.
    REFOLD_SCORES_WIDE(
        FOLD_PULLDOWN_CORE.out.summary,
        ch_long_tables,
        ch_interface_collected,
        REFOLD_SAMPLE_SCORES.out.scores,
        params.refold_metrics,
        REFOLD_PREPARE_INPUTS.out.dropped_chains,
        FOLD_PULLDOWN_CORE.out.entity_report,
    )

    emit:
    scores = REFOLD_SCORES_WIDE.out.scores
    spec = REFOLD_SPEC.out.spec
    sample_scores = REFOLD_SAMPLE_SCORES.out.scores
    fold_scores = FOLD_PULLDOWN_CORE.out.scores
    summary = FOLD_PULLDOWN_CORE.out.summary
    predictions = FOLD_PULLDOWN_CORE.out.predictions
    rmsd = ch_rmsd_tables
    selection = SELECT_FOR_REFOLD.out.report
}

// Key on (design, engine, batch, sample): a monomer is only comparable with the
// complex the same engine built, and the batch and sample keep the comparison
// one-to-one. The monomer and the complex folds run the same batching and the
// same seeds, so a sample label matches its counterpart. Without this every
// monomer sample would pair with every complex sample, giving a grid of N x N
// comparisons rather than N.
def refoldSampleKey(Map meta) {
    return [
        meta.id.toString(),
        meta.fold_tool.toString(),
        meta.fold_batch.toString(),
        meta.fold_sample.toString(),
    ]
}
