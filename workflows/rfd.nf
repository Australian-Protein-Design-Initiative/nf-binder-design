#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

/*
RFDiffusion-based binder design workflow

Usage via main.nf:
  nextflow run main.nf --method rfd --input_pdb target.pdb --rfd_n_designs=10

*/

// Default parameters
params.input_pdb = false
params.outdir = 'results'

params.design_name = 'design_ppi'
params.contigs = ''
params.hotspot_res = false
params.rfd_batch_size = 1
params.rfd_n_designs = 2
params.rfd_model_path = false
params.rfd_config = false
params.rfd_noise_scale = 0
params.rfd_extra_args = ''
params.rfd_compress_trajectories = true
// RFdiffusion inference (CUDA default; override on Pawsey Setonix — see pawsey_setonix.config)
params.rfd_command = 'python /app/RFdiffusion/scripts/run_inference.py'
params.rfd_model_directory_path = false

params.pmpnn_relax_cycles = 3
params.pmpnn_seqs_per_struct = 1
params.pmpnn_weights = false
params.pmpnn_temperature = 0.000001
params.pmpnn_augment_eps = 0
params.pmpnn_omit_aas = 'CX'

params.max_rg = false
params.rfd_filters = false

params.af2ig_recycle = 3



params.foldseek_af2ig_filters = false

// Refold scoring. Its knobs - --refold_with, --refold_filter, --refold_sort_by,
// --refold_max and what it reports - are shared by every design workflow and live in
// conf/refold.config; nextflow.config derives --refold_publish_dir and --fold_publish_dir
// from --method.

params.require_gpu = true
params.gpu_devices = ''
params.gpu_slots_per_device = 1
params.gpu_lock_timeout = 14400

params.rfd_backbone_models = false

include { RFDIFFUSION } from '../modules/local/rfd/rfdiffusion'
include { SILENT_FROM_PDBS } from '../modules/local/rfd/silentfrompdbs'
include { DL_BINDER_DESIGN_PROTEINMPNN } from '../modules/local/rfd/dl_binder_design'
include { AF2_INITIAL_GUESS } from '../modules/local/rfd/af2_initial_guess'
include { FILTER_DESIGNS } from '../modules/local/rfd/filter_designs'
include { AF2IG_SCORE_FILTER } from '../modules/local/rfd/af2ig_score_filter'

include { UNIQUE_ID } from '../modules/local/common/unique_id'

include { AF2IG_SCORING } from '../subworkflows/local/af2ig_scoring'
include { REFOLD } from '../subworkflows/local/refold'
include {
    checkRefoldParamRenames
    refoldEngines
    refoldHelpText
    refoldSelection
} from '../modules/local/common/refold_select_utils'
include { helpSection } from '../modules/local/common/help_sections'

include { FOLDSEEK_SEARCH } from '../subworkflows/local/foldseek_search'
include { FOLDSEEK_PREPARE_QUERIES } from '../modules/local/foldseek/foldseek_prepare_queries'
include { foldValidationValidate } from '../modules/local/fold/common/fold_validation'
include { foldParams } from '../modules/local/fold/common/fold_params'

workflow RFD {

    main:

    // Show help message
    if (params.input_pdb == false && params.rfd_backbone_models == false) {
        log.info(
            """
        ==================================================================
        PROTEIN BINDER DESIGN PIPELINE - RFDiffusion
        ==================================================================

        ${helpSection('DESIGN - generating binders')}

        Required arguments:
            --input_pdb           Input PDB file for the target

            __or__

            --rfd_backbone_models Existing RFDiffusion backbone models - skips running RFDiffusion and uses these instead (glob accepted, eg 'results/rfdiffusion/pdbs/*.pdb)

            Optional arguments:
                --outdir              Output directory [default: ${params.outdir}]
                --design_name         Name of the design, used for output file prefixes [default: ${params.design_name}]
                --contigs             Contig map for RFdiffusion [default: ${params.contigs}]
                --hotspot_res         Hotspot residues, eg "A473,A995,A411,A421" - you must include the chain ID in every hotspot [default: ${params.hotspot_res}]
                --rfd_batch_size      Number of designs per batch [default: ${params.rfd_batch_size}]
                --rfd_model_path      Path to RFdiffusion model checkpoint file - leaving unset will allow RFDiffusion to choose based on other parameters [default: ${params.rfd_model_path}]
                --rfd_extra_args      Extra arguments for RFdiffusion [default: ${params.rfd_extra_args}]
                --rfd_config          'base', 'symmetry' or a path to a YAML file [default: ${params.rfd_config}]
                --rfd_compress_trajectories Compress trajectories with gzip [default: ${params.rfd_compress_trajectories}]
                --pmpnn_weights       Path to ProteinMPNN weights file (leave unset to use default weights) [default: ${params.pmpnn_weights}]
                --pmpnn_temperature   Temperature for ProteinMPNN [default: ${params.pmpnn_temperature}]
                --pmpnn_augment_eps   Variance of random noise to add to the atomic coordinates ProteinMPNN [default: ${params.pmpnn_augment_eps}]
                --pmpnn_relax_cycles  Number of relax cycles for ProteinMPNN [default: ${params.pmpnn_relax_cycles}]
                --pmpnn_seqs_per_struct Number of sequences per structure for ProteinMPNN [default: ${params.pmpnn_seqs_per_struct}]
                --pmpnn_omit_aas      A string of all residue types (one letter case-insensitive) that should not appear in the design [default: ${params.pmpnn_omit_aas}]
                --max_rg              Maximum radius of gyration for backbone filtering [default: disabled]
                --rfd_filters         Semicolon-separated list of filters for RFDiffusion backbones, eg "rg<25;compactness>0.8" [default: disabled]
                
                --af2ig_recycle       Number of recycle cycles for AF2 initial guess [default: ${params.af2ig_recycle}]

        ${helpSection('REFOLDING - secondary validation')}

            ${refoldHelpText(params)}

        ${helpSection('STRUCTURAL NOVELTY - database similarity')}

            FoldSeek (optional, enabled with --do_foldseek):
                --do_foldseek                 Enable FoldSeek structural similarity search on AF2IG designs
                --foldseek_af2ig_filters      Semicolon-separated filters to select AF2IG designs for FoldSeek
                                              [default: uses --refold_filter if set, otherwise disabled]
                --foldseek_database           Database to search [default: CATH50]
                                              Local search (default):
                                                - CATH50 (default) — CATH domain DB, combined AF2+PDB at 50% seq.id.
                                                - PDB              — Protein Data Bank
                                                - Alphafold/UniProt50 — AF2 clustered at 50% seq.id.
                                                - ESMAtlas30       — ESM metagenomic atlas at 30% seq.id.
                                                - BFMD             — Big Fantastic Multimer Database
                                                - BFVD             — Big Fantastic Virus Database
                                              Remote search (--foldseek_use_webserver true):
                                                - pdb100, afdb50, afdb-swissprot, afdb-proteome,
                                                  cath50, bfmd, BFVD, mgnify_esm30
                --foldseek_databases_path     Path to local databases directory (auto-downloaded if unset)
                --foldseek_use_webserver      Use FoldSeek web API instead of local search [default: false]
                --foldseek_mode               Search mode [default: 3diaa]
                --foldseek_maxaccept          Max accepted alignments per query [default: 1]
                --foldseek_gzip_output        Gzip TSV output [default: false]
                --foldseek_include_html_output  Include HTML report [default: false]
                --foldseek_cath_names_path    Path to local cath-names.txt (auto-downloaded if unset)
                                              CATH annotation is automatic when database name starts with "CATH"

        ${helpSection('SITE CONFIGURATION')}

            Shared with --method fold, and not knobs on any one step: the AlphaFold
            database and weights locations (--af2_db_path, --af2_data_dir,
            --af2_*_subpath, --af3_model_dir, --af3_db_dir, --esmfold2_weights_dir),
            ColabFold DBs (--uniref30, --colabfold_envdb), the kernel caches,
            --af3_flash_attention, --esmfold2_kernel_backend and --boltz_num_workers.
            See --method fold --help for those.

                --require_gpu           Fail tasks that go too slow without a GPU if no GPU is detected [default: ${params.require_gpu}]
                --gpu_devices           GPU devices to use (comma-separated list or 'all') [default: ${params.gpu_devices}]
                --gpu_slots_per_device  Concurrent tasks allowed per GPU [default: ${params.gpu_slots_per_device}]
                --gpu_lock_timeout      Seconds a task waits for a free GPU [default: ${params.gpu_lock_timeout}]

        """.stripIndent()
        )
        exit(1)
    }

    // Refolding is the held-out second opinion after AF2 initial guess has already
    // cofolded every design, so --refold_with takes any engine the fold stack knows.
    checkRefoldParamRenames(params, 'rfd')
    refold_engines = refoldEngines(params, 'rfd', log)
    refold_selection = refoldSelection(params, 'rfd', log)

    if (refold_engines) {
        // Every design pair is a 2-chain complex and the binder is folded query-only,
        // exactly as in --method fold_pulldown.
        refold_validation = foldValidationValidate(params, refold_engines, [
            hasMultimer: true,
            af2DbPath: params.af2_db_path,
            pulldown: true,
        ])
        refold_errors = refold_validation[0]
        refold_warnings = refold_validation[1]
        refold_warnings.each { log.warn("rfd: --refold_with: ${it}") }
        if (refold_errors) {
            error("rfd: --refold_with: ${refold_errors.join('\nrfd: --refold_with: ')}")
        }
    }

    // Generate unique ID for this run
    UNIQUE_ID()
    ch_unique_id = UNIQUE_ID.out.id_file.map { it.text.trim() }

    if (!params.input_pdb && !params.rfd_backbone_models) {
        throw new Exception('Either --input_pdb or --rfd_backbone_models must be provided')
    }

    // File inputs - converted to value channels with .first()
    // so these channels infinitely produce the file on demand
    if (params.rfd_config) {
        ch_rfd_config = Channel.fromPath(params.rfd_config).first()
    }
    else {
        ch_rfd_config = Channel.value(false)
    }
    if (params.input_pdb) {
        ch_input_pdb = Channel.fromPath(params.input_pdb).first()
    }
    else {
        ch_input_pdb = Channel.value(false)
    }
    if (params.rfd_model_path) {
        ch_rfd_model_path = Channel.fromPath(params.rfd_model_path).first()
    }
    else {
        ch_rfd_model_path = Channel.value(false)
    }

    def hotspot_res = params.hotspot_res
    // We ensure hotspot_res has [square_brackets] by trimming any existing brackets and adding them back
    if (params.hotspot_res) {
        // Remove any leading/trailing whitespace, '[' and ']' characters, then add brackets back
        hotspot_res = params.hotspot_res.trim().replaceAll(/^\[+/, '').replaceAll(/\]+\$/, '')
        hotspot_res = "[${params.hotspot_res}]"
    }

    // Create channel of start numbers for batches
    def rfd_n_designs = params.rfd_n_designs as int
    def rfd_batch_size = params.rfd_batch_size as int
    ch_rfd_startnum = Channel.of(0..(rfd_n_designs - 1))
        .filter { v -> v % rfd_batch_size == 0 }

    if (params.rfd_backbone_models) {
        ch_rfd_backbone_models = Channel.fromPath("${params.rfd_backbone_models}")
    }
    else {
        // Run RFdiffusion in batches
        RFDIFFUSION(
            ch_rfd_config,
            ch_input_pdb,
            ch_rfd_model_path,
            params.contigs,
            hotspot_res,
            params.rfd_batch_size,
            ch_rfd_startnum,
            ch_unique_id,
        )
        ch_rfd_backbone_models = RFDIFFUSION.out.pdbs.flatten()
    }

    if (params.rfd_filters) {
        FILTER_DESIGNS(
            ch_rfd_backbone_models,
            params.rfd_filters,
            'A',
            'rfdiffusion',
        )
        ch_filtered_backbones = FILTER_DESIGNS.out.accepted
    }
    else {
        ch_filtered_backbones = ch_rfd_backbone_models
    }

    // Create a channel that repeats each PDB params.pmpnn_seqs_per_struct times
    // and pairs it with an index from 0 to pmpnn_seqs_per_struct-1
    def pmpnn_seqs_per_struct = params.pmpnn_seqs_per_struct as int
    ch_pmpnn_inputs = ch_filtered_backbones
        | combine(Channel.of(0..(pmpnn_seqs_per_struct - 1)))

    // Run ProteinMPNN (dl_binder_design) on backbone-only PDBs
    DL_BINDER_DESIGN_PROTEINMPNN(
        ch_pmpnn_inputs.map { pdb, idx -> pdb },
        Channel.value(1),
        params.pmpnn_relax_cycles,
        params.pmpnn_weights,
        params.pmpnn_temperature,
        params.pmpnn_augment_eps,
        ch_pmpnn_inputs.map { pdb, idx -> idx },
    )

    // Run AF2 initial guess to build/refine sidechains for compatible sequence
    AF2_INITIAL_GUESS(
        DL_BINDER_DESIGN_PROTEINMPNN.out.pdbs
    )

    af2ig_scores = AF2_INITIAL_GUESS.out.pdbs_with_scores
        .map { pdbs, scores -> scores }
        .collectFile(
            name: 'af2ig_scores.tsv',
            storeDir: "${params.outdir}/rfd/af2_initial_guess",
            keepHeader: true,
            skip: 1,
        )

    // Refold scoring: a held-out second opinion on the designs AF2 initial guess has
    // already cofolded, with whatever engines --refold_with names. Which designs go
    // through is chosen from the AF2IG scores by --refold_filter / --refold_sort_by /
    // --refold_max (see subworkflows/local/refold_select.nf).
    //
    // The design id is the AF2IG name without its _model_0 suffix, which is what the
    // AF2IG score table calls `description` and what combined_scores.tsv merges on.
    def ch_af2ig_score_rows = AF2_INITIAL_GUESS.out.pdbs_with_scores
        .map { _pdbs, scores -> scores }
        .splitCsv(header: true, sep: '\t')
        .map { row -> tuple(row.description.toString(), row as Map) }

    def ch_af2ig_scored = AF2_INITIAL_GUESS.out.pdbs
        .flatten()
        .map { pdb -> tuple(pdb.baseName.replaceFirst(/_model_0$/, ''), pdb) }
        .join(ch_af2ig_score_rows)
        .map { id, pdb, scores -> tuple([id: id], pdb, scores) }

    ch_refold_scores = Channel.empty()
    if (refold_engines) {
        REFOLD(
            ch_af2ig_scored,
            (params.refold_binder_chain ?: 'A').toString().split(',').collect { it.trim() }.findAll { it },
            (params.refold_target_chain ?: 'B').toString().split(',').collect { it.trim() }.findAll { it },
            refold_selection,
            refold_engines,
            foldParams(params, 'msa_method'),
            Channel.value(file("${projectDir}/assets/dummy_files/no_refold_bonds.cif")),
        )
        ch_refold_scores = REFOLD.out.scores
    }

    AF2IG_SCORING(
        AF2_INITIAL_GUESS.out.pdbs,
        AF2_INITIAL_GUESS.out.scores,
        'A',  // binder_chain
        ch_refold_scores.ifEmpty(file("${projectDir}/assets/dummy_files/empty")),
        params.outdir,
    )

    // FoldSeek structural search on AF2IG-filtered designs (optional)
    if (params.do_foldseek) {
        // Determine filters: use foldseek-specific filters, or fall back to the
        // refold's own threshold gate
        def foldseek_filters = params.foldseek_af2ig_filters ?: refold_selection.filter

        if (foldseek_filters) {

            AF2IG_SCORE_FILTER(
                AF2_INITIAL_GUESS.out.pdbs_with_scores.map { pdbs, scores -> scores },
                AF2_INITIAL_GUESS.out.pdbs_with_scores.map { pdbs, scores -> pdbs },
                foldseek_filters,
            )
            ch_foldseek_pdbs_in = AF2IG_SCORE_FILTER.out.accepted.flatten()
        } else {
            ch_foldseek_pdbs_in = AF2_INITIAL_GUESS.out.pdbs
        }

        // Extract design (shorter/binder) chain from complexes
        FOLDSEEK_PREPARE_QUERIES(ch_foldseek_pdbs_in, 0)

        ch_foldseek_pdbs = FOLDSEEK_PREPARE_QUERIES.out.design_chains
        ch_foldseek_meta = Channel.of([id: 'rfd_foldseek'])

        FOLDSEEK_SEARCH(ch_foldseek_pdbs, ch_foldseek_meta)

        FOLDSEEK_SEARCH.out.tsv.subscribe { f -> }
    }

    emit:
    scores = AF2IG_SCORING.out.scores
    foldseek_tsv = params.do_foldseek ? FOLDSEEK_SEARCH.out.tsv : Channel.empty()
    foldseek_tsv_annotated = params.do_foldseek ? FOLDSEEK_SEARCH.out.tsv_annotated : Channel.empty()
    foldseek_html = params.do_foldseek ? FOLDSEEK_SEARCH.out.html : Channel.empty()
}
