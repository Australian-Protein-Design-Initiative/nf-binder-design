#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

/*
RFDiffusion partial diffusion workflow for binder optimization

Usage via main.nf:
  nextflow run main.nf --method rfd_partial --input_pdb 'designs/*.pdb' --binder_chain 'A'

*/

// Default parameters
params.input_pdb = false
params.outdir = 'results'

params.design_name = 'fuzzed_ppi'
params.binder_chain = 'A'
params.target_contigs = 'auto'
params.hotspot_res = false
params.rfd_batch_size = 10
params.rfd_n_partial_per_binder = 10
params.rfd_model_path = false
params.rfd_config = 'base'
params.rfd_noise_scale = 0
params.rfd_partial_T = 20
params.rfd_extra_args = ''
params.skip_renumber = false
params.rfd_compress_trajectories = true

params.pmpnn_relax_cycles = 3
params.pmpnn_seqs_per_struct = 1
params.pmpnn_weights = false
params.pmpnn_temperature = 0.000001
params.pmpnn_augment_eps = 0
params.pmpnn_omit_aas = 'CX'

params.max_rg = false
params.rfd_filters = false

params.af2ig_recycle = 3



// Refold scoring. Its knobs - --refold_with, --refold_filter, --refold_sort_by,
// --refold_max and what it reports - are shared by every design workflow and live in
// conf/refold.config; nextflow.config derives --refold_publish_dir and --fold_publish_dir
// from --method.

params.require_gpu = true
params.gpu_devices = ''
params.gpu_slots_per_device = 1
params.gpu_lock_timeout = 14400

include { RFDIFFUSION } from '../modules/local/rfd/rfdiffusion'
include { RFDIFFUSION_PARTIAL } from '../modules/local/rfd/rfdiffusion_partial'
include { SILENT_FROM_PDBS } from '../modules/local/rfd/silentfrompdbs'
include { DL_BINDER_DESIGN_PROTEINMPNN } from '../modules/local/rfd/dl_binder_design'
include { AF2_INITIAL_GUESS } from '../modules/local/rfd/af2_initial_guess'
include { GET_CONTIGS } from '../modules/local/rfd/get_contigs'
include { RENUMBER_RESIDUES } from '../modules/local/rfd/renumber_residues'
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
include { foldValidationValidate } from '../modules/local/fold/common/fold_validation'
include { foldParams } from '../modules/local/fold/common/fold_params'

// Validate numeric parameters
def validate_numeric(param_name, value) {
    if (value instanceof Number) {
        return
    }
    if (value instanceof String && value.trim().isNumber()) {
        return
    }
    error("Parameter ${param_name} must be a number, got: ${value} (${value?.getClass()?.getName()})")
}

// Special handling for rfd_partial_T - can be a single value or comma-separated list
def validate_rfd_partial_T(value) {
    if (value instanceof Number) {
        return [value]
    }
    else if (value instanceof String) {
        try {
            // Try to parse as comma-separated list of numbers
            return value.split(',').collect { it.trim().toInteger() }
        }
        catch (Exception e) {
            error("Parameter rfd_partial_T must be a number or comma-separated list of numbers, got: ${value}")
        }
    }
    else {
        error("Parameter rfd_partial_T must be a number or comma-separated list of numbers, got: ${value} (${value.getClass().getName()})")
    }
}

def validate_params() {
    validate_numeric('rfd_batch_size', params.rfd_batch_size)
    validate_numeric('rfd_n_partial_per_binder', params.rfd_n_partial_per_binder)
    validate_numeric('rfd_noise_scale', params.rfd_noise_scale)
    validate_numeric('pmpnn_relax_cycles', params.pmpnn_relax_cycles)
    validate_numeric('pmpnn_seqs_per_struct', params.pmpnn_seqs_per_struct)
}

workflow RFD_PARTIAL {

    main:

    validate_params()
    def partial_T_values = validate_rfd_partial_T(params.rfd_partial_T)

    // Show help message
    if (params.input_pdb == false) {
        log.info(
            """
        ==================================================================
        PROTEIN BINDER DESIGN PIPELINE - RFDiffusion Partial
        ==================================================================

        ${helpSection('DESIGN - generating binders')}

        Required arguments:
            --input_pdb           Input PDBs file for the binders to diffuse (* glob accepted)

        Optional arguments:
            --outdir              Output directory [default: ${params.outdir}]
            --design_name         Name of the design, used for output file prefixes [default: ${params.design_name}]
            --target_contigs      Contig map for target chain(s) - 'auto' to detect from PDB, or specify manually [default: ${params.target_contigs}]
            --binder_chain        Chain ID of the binder chain [default: ${params.binder_chain}]
            --hotspot_res         Hotspot residues, eg "A473,A995,A411,A421" - you must include the chain ID in every hotspot [default: ${params.hotspot_res}]
            --skip_renumber       Skip the residue renumbering step [default: ${params.skip_renumber}]
            --rfd_batch_size      Number of designs per batch [default: ${params.rfd_batch_size}]
            --rfd_n_partial_per_binder Number of partial diffused designs per binder [default: ${params.rfd_n_partial_per_binder}]
            --rfd_model_path      Path to RFdiffusion model checkpoint file - you probaby don't want to set this manually [default: ${params.rfd_model_path}]
            --rfd_extra_args      Extra arguments for RFdiffusion [default: ${params.rfd_extra_args}]
            --rfd_config          'base', 'symmetry' or a path to a YAML file [default: ${params.rfd_config}]
            --rfd_partial_T       Number of timesteps to run partial diffusion for (lower = less diffusion)
                                Can be a single value or comma-separated list like "5,10,20,50" [default: ${params.rfd_partial_T}]
            --rfd_compress_trajectories Compress trajectories with gzip [default: ${params.rfd_compress_trajectories}]

            --pmpnn_relax_cycles  Number of relax cycles for ProteinMPNN [default: ${params.pmpnn_relax_cycles}]
            --pmpnn_seqs_per_struct Number of sequences per structure for ProteinMPNN [default: ${params.pmpnn_seqs_per_struct}]
            --pmpnn_weights       Path to ProteinMPNN weights file (leave unset to use default weights) [default: ${params.pmpnn_weights}]
            --pmpnn_temperature   Temperature for ProteinMPNN [default: ${params.pmpnn_temperature}]
            --pmpnn_augment_eps   Variance of random noise to add to the atomic coordinates ProteinMPNN [default: ${params.pmpnn_augment_eps}]
            --pmpnn_omit_aas      A string of all residue types (one letter case-insensitive) that should not appear in the design [default: ${params.pmpnn_omit_aas}]
            --rfd_filters         Semicolon-separated list of filters for RFDiffusion backbones, eg "rg<25;compactness>0.8" [default: disabled]

            --af2ig_recycle       Number of recycle cycles for AF2 initial guess [default: ${params.af2ig_recycle}]

        ${helpSection('REFOLDING - secondary validation')}

        ${refoldHelpText(params)}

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
    checkRefoldParamRenames(params, 'rfd_partial')
    refold_engines = refoldEngines(params, 'rfd_partial', log)
    refold_selection = refoldSelection(params, 'rfd_partial', log)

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
        refold_warnings.each { log.warn("rfd_partial: --refold_with: ${it}") }
        if (refold_errors) {
            error("rfd_partial: --refold_with: ${refold_errors.join('\nrfd_partial: --refold_with: ')}")
        }
    }

    // Generate unique ID for this run
    UNIQUE_ID()
    ch_unique_id = UNIQUE_ID.out.id_file.map { it.text.trim() }

    if (!params.input_pdb) {
        throw new Exception('--input_pdb must be provided')
    }

    // File inputs - converted to value channels with .first()
    // so these channels infinitely produce the file on demand
    ch_rfd_config = Channel.fromPath(params.rfd_config).first()
    ch_input_pdb = Channel.fromPath(params.input_pdb)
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

    // We renumber the residues in each chain to be 1 to chain_length
    // irrespective of missing non-sequential residue numbers etc
    // The --binder_chain is always set to chain A, with the non-diffusable chains
    // coming after it.
    if (params.skip_renumber) {
        // Skip renumbering and use input PDBs directly
        ch_preprocessed_pdb = ch_input_pdb
        log.info('Skipping residue renumbering as --skip-renumber was set')
    }
    else {
        // Warn about renumbering when using hotspot residues
        if (params.hotspot_res) {
            log.warn('WARNING: Target residues will be renumbered starting at 1 - do your chosen hotspots account for this?')
        }
        else {
            log.warn('WARNING: No hotspots defined - binders will tend to drift from target')
        }

        // Apply renumbering as normal
        ch_preprocessed_pdb = ch_input_pdb.map { pdb -> [pdb, params.binder_chain] }
            | RENUMBER_RESIDUES
    }

    // Get contigs string for each input PDB
    // NOTE/HACK: We hardcode 'A' here, since RENUMBER_RESIDUES always
    // makes the binder chain 'A'
    def binder_chain_for_contigs = params.skip_renumber ? params.binder_chain : 'A'
    ch_contigs = ch_preprocessed_pdb.map { pdb -> [pdb, binder_chain_for_contigs] }
        | GET_CONTIGS

    // Create batches with contigs
    def rfd_n_partial = params.rfd_n_partial_per_binder as int
    def rfd_batch_size = params.rfd_batch_size as int
    ch_contigs
        | map { input_pdb, contigs ->
            def num_batches = (rfd_n_partial / rfd_batch_size).toInteger()
            // Create jobs for each combination of batch and partial_T
            def all_jobs = []
            partial_T_values.each { partial_T ->
                (0..<num_batches).each { batchNum ->
                    all_jobs << tuple(input_pdb, contigs, batchNum * rfd_batch_size, partial_T)
                }
            }
            return all_jobs
        }
        | flatMap()
        | set { ch_rfd_jobs }

    // Run RFdiffusion with partial diffusion in batches
    RFDIFFUSION_PARTIAL(
        ch_rfd_config,
        ch_rfd_jobs.map { input_pdb, contigs, start, partial_T -> input_pdb },
        ch_rfd_model_path,
        ch_rfd_jobs.map { input_pdb, contigs, start, partial_T -> contigs },
        hotspot_res,
        params.rfd_batch_size,
        ch_rfd_jobs.map { input_pdb, contigs, start, partial_T -> start },
        ch_unique_id,
        ch_rfd_jobs.map { input_pdb, contigs, start, partial_T -> partial_T },
    )
    ch_rfd_backbone_models = RFDIFFUSION_PARTIAL.out.pdbs.flatten()

    if (params.rfd_filters) {
        FILTER_DESIGNS(
            ch_rfd_backbone_models,
            params.rfd_filters,
            binder_chain_for_contigs,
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
        default_target = binder_chain_for_contigs == 'B' ? 'A' : 'B'
        REFOLD(
            ch_af2ig_scored,
            (params.refold_binder_chain ?: binder_chain_for_contigs).toString().split(',').collect { it.trim() }.findAll { it },
            (params.refold_target_chain ?: default_target).toString().split(',').collect { it.trim() }.findAll { it },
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
        binder_chain_for_contigs,
        ch_refold_scores.ifEmpty(file("${projectDir}/assets/dummy_files/empty")),
        params.outdir,
    )

    emit:
    scores = AF2IG_SCORING.out.scores
}
