#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

/*
BindCraft binder design workflow

Usage via main.nf:
  nextflow run main.nf --method bindcraft --input_pdb target.pdb --target_chains A

*/

params.outdir = 'results'
params.bindcraft_advanced_settings_preset = 'default_4stage_multimer'
params.bindcraft_filters_preset = 'default_filters'
params.design_name = 'bindcraft_design'
params.input_pdb = false
params.hotspot_res = false
params.hotspot_subsample = 1.0
params.target_chains = false
params.binder_length_range = '60-150'
params.contigs = false
params.bindcraft_n_traj = 10
params.bindcraft_batch_size = 1
params.bindcraft_compress_html = true
params.bindcraft_compress_pdb = true
// Refold scoring. Its knobs - --refold_with, --refold_filter, --refold_sort_by,
// --refold_max and what it reports - are shared by every design workflow and live in
// conf/refold.config; nextflow.config derives --refold_publish_dir and --fold_publish_dir
// from --method.

params.require_gpu = true
params.gpu_devices = ''
params.gpu_slots_per_device = 1
params.gpu_lock_timeout = 14400


include { TRIM_TO_CONTIGS } from '../modules/local/common/trim_to_contigs'
include { BINDCRAFT_CREATE_SETTINGS } from '../modules/local/bindcraft/bindcraft_create_settings'
include { BINDCRAFT as BINDCRAFT_PROCESS } from '../modules/local/bindcraft/bindcraft'
include { BINDCRAFT_REPORTING } from '../modules/local/bindcraft/bindcraft_reporting'
include { resolveInputPdbs; makeBindcraftBatchId } from '../modules/local/bindcraft/bindcraft_utils'
include { FOLDSEEK_SEARCH } from '../subworkflows/local/foldseek_search'
include { FOLDSEEK_PREPARE_QUERIES } from '../modules/local/foldseek/foldseek_prepare_queries'
include { REFOLD } from '../subworkflows/local/refold'
include {
    checkRefoldParamRenames
    refoldEngines
    refoldHelpText
    refoldIdColumn
    refoldStripModelSuffix
    refoldSelection
} from '../modules/local/common/refold_select_utils'
include { helpSection } from '../modules/local/common/help_sections'
include { foldValidationValidate } from '../modules/local/fold/common/fold_validation'
include { foldParams } from '../modules/local/fold/common/fold_params'

// Function to validate hotspot_res parameter format
def parseHotspotResidues(hotspot_res) {
    // Omitted --hotspot_res leaves the default false; --hotspot_res "" is parsed as true.
    if (hotspot_res == null || hotspot_res == false || hotspot_res == true) {
        return false
    }

    if (!(hotspot_res instanceof CharSequence)) {
        error "Invalid hotspot_res type: expected a string or omitted/false/empty for no hotspots."
    }

    // Empty string means no hotspots
    if (hotspot_res == "") {
        return false
    }

    // Split by comma and trim whitespace
    def residues = hotspot_res.split(',').collect { it.trim() }.findAll { !it.isEmpty() }

    def normalised_hotspot_res = residues.join(',')
    if (normalised_hotspot_res != hotspot_res) {
        log.warn "Normalised --hotspot_res from '${hotspot_res}' to '${normalised_hotspot_res}'"
    }

    if (residues.isEmpty()) {
        return false
    }

    // Check each residue follows the format {chainID}{resnum}
    def pattern = ~/^[A-Z]\d+$/

    residues.each { residue ->
        if (!(residue =~ pattern)) {
            error "Invalid hotspot residue format: '${residue}'. Hotspots must be specified like: 'A12,A15,A99' (comma separated {chainID}{resnum})."
        }
    }

    return normalised_hotspot_res
}

// Function to validate binder_length_range parameter format
def validateBinderLengthRange(binder_length_range) {
    if (binder_length_range == null) {
        return true  // No validation needed if parameter is not provided
    }

    // Check for empty or whitespace-only string
    if (binder_length_range.trim().isEmpty()) {
        error "Invalid binder_length_range format: '${binder_length_range}'. Binder length range cannot be empty or whitespace only."
    }

    // Check format: two integers separated by dash
    def pattern = ~/^\d+-\d+$/
    if (!(binder_length_range =~ pattern)) {
        error "Invalid binder_length_range format: '${binder_length_range}'. Binder length range must be specified like: '60-150' (two integers separated by dash)."
    }

    // Split by dash and convert to integers
    def parts = binder_length_range.split('-')
    def min_length = Integer.parseInt(parts[0])
    def max_length = Integer.parseInt(parts[1])

    // Check that first value is less than or equal to second value
    if (min_length > max_length) {
        error "Invalid binder_length_range: '${binder_length_range}'. First value (${min_length}) must be less than or equal to second value (${max_length})."
    }

    return true
}

// Function to validate target_chains parameter format
def validateTargetChains(target_chains) {
    if (target_chains == null) {
        return true  // No validation needed if parameter is not provided
    }

    // Check for empty or whitespace-only string
    if (target_chains.trim().isEmpty()) {
        error "Invalid target_chains format: '${target_chains}'. Target chains cannot be empty or whitespace only."
    }

    // Split by comma and trim whitespace
    def chains = target_chains.split(',').collect { it.trim() }

    // Check for empty elements (e.g., "A," or ",A" or "A,,B")
    if (chains.any { it.isEmpty() }) {
        error "Invalid target_chains format: '${target_chains}'. Target chains must be specified like: 'A' or 'A,C' (comma separated single capital letters, no empty elements)."
    }

    // Check each chain ID is a single capital letter
    def pattern = ~/^[A-Z]$/

    chains.each { chain ->
        if (!(chain =~ pattern)) {
            error "Invalid target chain format: '${chain}'. Target chains must be specified like: 'A' or 'A,C' (comma separated single capital letters)."
        }
    }

    return chains
}

// Function to extract chain IDs from contigs string
def extractChainsFromContigs(contigs) {
    if (!contigs) {
        return []
    }

    // Find all capital letters in the contigs string
    def chainPattern = ~/[A-Z]/
    def matches = contigs.findAll(chainPattern)
    return matches.unique()
}

// Function to validate chain consistency between hotspot_res and target_chains
def validateChainConsistency(hotspot_residues, target_chains) {
    if (hotspot_residues == true || target_chains == true) {
        return true  // No validation needed if either parameter is not provided
    }

    // Extract chain IDs from hotspot residues
    def hotspot_chains = hotspot_residues.collect { residue ->
        residue[0]  // First character is the chain ID
    }.unique()

    // Check if all hotspot chains are in target chains
    def missing_chains = hotspot_chains.findAll { chain ->
        !target_chains.contains(chain)
    }

    if (missing_chains.size() > 0) {
        error "Chain consistency validation failed. Hotspot residues reference chains: ${hotspot_chains}, target chains specified: ${target_chains}, missing chains in target_chains: ${missing_chains}. All chains used in hotspot_res must be listed in target_chains."
    }

    return true
}

workflow BINDCRAFT {

    main:

    if (!params.input_pdb) {
        log.info"""
        ==================================================================
        BINDCRAFT NEXTFLOW WRAPPER
        ==================================================================

        ${helpSection('DESIGN - generating binders')}

        Required arguments:
            --input_pdb                        Input PDB file, a directory of PDB files, or a quoted glob (e.g. 'input/*.pdb').
                                               --bindcraft_n_traj trajectories are run per input PDB.

        Optional arguments:
            --outdir                  Output directory [default: ${params.outdir}]
            --design_name             Name of the design, used for output file prefixes.
                                      Batch IDs are <pdbName>_<batchIndex> [default: ${params.design_name}]
            --target_chains           Target chain(s) for binder design, "A" or "A,B" (mutually exclusive with --contigs) [default: ${params.target_chains}]
            --hotspot_res             Optional. Hotspot residues, eg "A473,A995,A411,A421" (chain ID per residue). Omit or pass "" for no hotspots.
            --contigs                 Contigs to trim input PDB to, eg "[F2-23/F84-175/F205-267/0 G91-171/G209-263/0]" (mutually exclusive with --target_chains, automatically extracts target chains)
            --binder_length_range     Dash-separated min and max length for binders [default: ${params.binder_length_range}]
            --hotspot_subsample       Fraction of hotspot residues to randomly subsample (0.0-1.0) [default: ${params.hotspot_subsample}]
            --bindcraft_n_traj        Number of design attempts (trajectories) per input PDB [default: ${params.bindcraft_n_traj}]
            --bindcraft_batch_size    Number of designs to generate per batch [default: ${params.bindcraft_batch_size}]
            --bindcraft_advanced_settings_preset
                                      Preset for advanced settings [default: ${params.bindcraft_advanced_settings_preset}]
            --bindcraft_filters_preset
                                      Preset for filters [default: ${params.bindcraft_filters_preset}]
            --bindcraft_compress_html
                                      Compress batch output *.html) file with gzip [default: ${params.bindcraft_compress_html}]
            --bindcraft_compress_pdb
                                      Compress batch output *.pdb with gzip [default: ${params.bindcraft_compress_pdb}]

        ${helpSection('REFOLDING - secondary validation')}

        ${refoldHelpText(params)}

        ${helpSection('STRUCTURAL NOVELTY - database similarity')}

        FoldSeek (optional, enabled with --do_foldseek):
            --do_foldseek                 Enable FoldSeek structural similarity search on accepted designs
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
        exit 1
    }

    // Refolding is the held-out second opinion after BindCraft's own AF2 pass has
    // already cofolded every accepted design.
    checkRefoldParamRenames(params, 'bindcraft')
    refold_engines = refoldEngines(params, 'bindcraft', log)
    refold_selection = refoldSelection(params, 'bindcraft', log)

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
        refold_warnings.each { log.warn("bindcraft: --refold_with: ${it}") }
        if (refold_errors) {
            error("bindcraft: --refold_with: ${refold_errors.join('\nbindcraft: --refold_with: ')}")
        }
    }

    // Validate parameters
    def hotspot_res = parseHotspotResidues(params.hotspot_res)
    validateBinderLengthRange(params.binder_length_range)

    // Handle mutual exclusivity of contigs and target_chains
    def target_chains
    if (params.contigs && params.target_chains) {
        error 'Cannot specify both --contigs and --target_chains. Use --contigs to automatically extract target chains, or use --target_chains to specify them manually.'
    } else if (params.contigs) {
        // Extract target chains from contigs
        def extracted_chains = extractChainsFromContigs(params.contigs)
        if (extracted_chains.size() == 0) {
            error "No chain IDs found in contigs string: '${params.contigs}'"
        } else {
            target_chains = extracted_chains.join(',')
            log.info "Extracted target chains from contigs: ${target_chains}"
        }
    } else if (params.target_chains) {
        // Use manually specified target_chains
        target_chains = validateTargetChains(params.target_chains)
        if (target_chains != true) {
            target_chains = target_chains.join(',')
        }
    } else {
        // Neither contigs nor target_chains specified
        error 'Must specify either --contigs or --target_chains. Use --contigs to automatically extract target chains from contigs string, or use --target_chains to manually specify target chains (e.g., "A" or "A,B").'
    }

    // Check chain consistency if both parameters are valid
    if (hotspot_res != false && target_chains != true) {
        validateChainConsistency(hotspot_res.split(','), target_chains)
}

    def input_pdbs = resolveInputPdbs(params.input_pdb)
    def bindcraft_n_traj = params.bindcraft_n_traj as int
    def bindcraft_batch_size = params.bindcraft_batch_size as int
    def batches = (0..(bindcraft_n_traj - 1)).collate(bindcraft_batch_size)
    log.info "BindCraft: ${input_pdbs.size()} input PDB(s) x ${bindcraft_n_traj} trajectories = ${input_pdbs.size() * bindcraft_n_traj} total, in ${input_pdbs.size() * batches.size()} batch task(s)"

    ch_input_pdb = Channel.fromList(input_pdbs)

    if (params.contigs) {
        TRIM_TO_CONTIGS(
            ch_input_pdb,
            params.contigs
        )
        ch_input_pdb = TRIM_TO_CONTIGS.out.pdb
    }

    ch_batch_info = Channel.fromList(batches.withIndex().collect { batch, index -> [index, batch.size()] })

    ch_jobs = ch_input_pdb
        .combine(ch_batch_info)
        .map { pdb, index, n_designs ->
            tuple(makeBindcraftBatchId(pdb, index), n_designs, pdb)
        }

    BINDCRAFT_CREATE_SETTINGS(
        ch_jobs,
        hotspot_res,
        target_chains,
        params.binder_length_range,
        params.design_name,
        params.hotspot_subsample
    )

    ch_bindcraft_in = ch_jobs
        .map { batch_id, _n_designs, pdb -> [batch_id, pdb] }
        .join(BINDCRAFT_CREATE_SETTINGS.out.settings)

    BINDCRAFT_PROCESS(
        ch_bindcraft_in,
        params.bindcraft_advanced_settings_preset,
        params.bindcraft_filters_preset,
        params.bindcraft_compress_html,
        params.bindcraft_compress_pdb
    )

    // Merge CSV outputs from each batch into master files
    ch_final_stats_merged = BINDCRAFT_PROCESS.out.final_stats_csv
        .collectFile(name: 'final_design_stats.csv',
                     storeDir: "${params.outdir}/bindcraft",
                     keepHeader: true,
                     skip: 1)    

    ch_trajectory_stats_merged = BINDCRAFT_PROCESS.out.trajectory_stats_csv
        .collectFile(name: 'trajectory_stats.csv',
                     storeDir: "${params.outdir}/bindcraft",
                     keepHeader: true,
                     skip: 1)

    ch_mpnn_design_stats_merged = BINDCRAFT_PROCESS.out.mpnn_design_stats_csv
        .collectFile(name: 'mpnn_design_stats.csv',
                     storeDir: "${params.outdir}/bindcraft",
                     keepHeader: true,
                     skip: 1)

    // Collect and sum failure_csv rows - each file has a header and single data row with numeric values to sum
    ch_failure_csv_merged = BINDCRAFT_PROCESS.out.failure_csv
        .collect()
        .map { files ->
            def header = ''
            def sums = [:]
            def columnOrder = []

            files.eachWithIndex { file, index ->
                def lines = file.readLines()
                if (lines.size() >= 2) {
                    if (index == 0) {
                        // Get header from first file
                        header = lines[0]
                        columnOrder = header.split(',')
                    // Initialize sums map
                    def values = lines[1].split(',')
                    columnOrder.eachWithIndex { col, i ->
                        def value = values[i]
                        try {
                            sums[col] = Integer.parseInt(value)
                             } catch (NumberFormatException e) {
                            sums[col] = value
                        }
                    }
                    } else {
                    // Sum values from subsequent files
                    def values = lines[1].split(',')
                    columnOrder.eachWithIndex { col, i ->
                        def value = values[i]
                        if (sums[col] instanceof Number) {
                            try {
                                sums[col] += Integer.parseInt(value)
                                 } catch (NumberFormatException e) {
                            // Skip non-numeric values
                            }
                        }
                    }
                    }
                }
            }

            // Create summed CSV content
            def summedValues = columnOrder.collect { col ->
                sums[col] instanceof Number ? sums[col].toString() : sums[col]
            }.join(',')
            return "${header}\n${summedValues}"
        }
        .collectFile(name: 'failure_csv.csv', storeDir: "${params.outdir}/bindcraft")

    // Collect per-batch directories into a single list for reporting
    ch_batch_dirs_list = BINDCRAFT_PROCESS.out.batch_dir.collect()

    // Generate BindCraft report
    BINDCRAFT_REPORTING(
        ch_batch_dirs_list,
        ch_failure_csv_merged,
        ch_final_stats_merged,
        ch_mpnn_design_stats_merged,
        ch_trajectory_stats_merged
    )

    // Phase: refold scoring (optional). BindCraft has already cofolded every accepted
    // design with its own AF2 pass, so this is the held-out second opinion: fold the
    // binder against the target again with the engines --refold_with names, and score
    // the result the way every other workflow does.
    //
    // final_design_stats.csv is BindCraft's own verdict on each design, and what
    // --refold_filter and --refold_sort_by select on. It exists only once every batch
    // has finished, so refolding here cannot overlap designing the way it does in rfd.
    ch_refold_scores = Channel.empty()
    if (refold_engines) {
        ch_bindcraft_score_rows = ch_final_stats_merged
            // quote: '"' because these are real CSVs, not comma-joined columns:
            // BindCraft writes InterfaceResidues as "B16,B19,B20,..." and several
            // amino-acid-count fields as quoted Python dicts. Nextflow's splitCsv does
            // no quote handling unless asked, so without this every embedded comma
            // starts a new column and each row's later fields shift left by however
            // many commas that row happened to contain. Nothing errors: the metrics
            // just silently come from the wrong columns, and a sort on Average_i_pTM
            // ranks designs on Average_pTM instead.
            .splitCsv(header: true, quote: '"')
            .map { row ->
                def id_column = refoldIdColumn(
                    row as Map,
                    ['Design', 'design', 'design_name', 'description', 'id', 'name'],
                    'bindcraft',
                )
                tuple(refoldStripModelSuffix(row[id_column].toString()), row as Map)
            }

        // remainder: true so a design with no row in the stats table still reaches the
        // refold rather than vanishing from it; the filter drops the mirror case, a
        // stats row whose structure was not among the accepted PDBs.
        //
        // Joined on the design name with BindCraft's _model<N> suffix removed: the
        // accepted structure is bindcraft_design_..._mpnn1_model2.pdb and its stats row
        // is bindcraft_design_..._mpnn1, so joining on the bare filename matches nothing
        // and every design reaches the refold with no scores to select on. The design id
        // keeps the suffix, because which model was accepted is part of what the design
        // is.
        ch_bindcraft_scored = BINDCRAFT_PROCESS.out.accepted_pdbs
            .flatten()
            .map { pdb -> tuple(refoldStripModelSuffix(pdb.baseName), pdb) }
            .join(ch_bindcraft_score_rows, remainder: true)
            .filter { _key, pdb, _scores -> pdb != null }
            .map { _key, pdb, scores -> tuple([id: pdb.baseName], pdb, (scores ?: [:]) as Map) }

        REFOLD(
            ch_bindcraft_scored,
            (params.refold_binder_chain ?: 'B').toString().split(',').collect { it.trim() }.findAll { it },
            (params.refold_target_chain ?: 'A').toString().split(',').collect { it.trim() }.findAll { it },
            refold_selection,
            refold_engines,
            foldParams(params, 'msa_method'),
            Channel.value(file("${projectDir}/assets/dummy_files/no_refold_bonds.cif")),
        )
        ch_refold_scores = REFOLD.out.scores
    }

    // Phase: FoldSeek structural search on accepted designs (optional)
    if (params.do_foldseek) {
        // Accepted PDBs are full complexes — extract design (shorter/binder) chains
        FOLDSEEK_PREPARE_QUERIES(BINDCRAFT_PROCESS.out.accepted_pdbs, 0)

        ch_foldseek_pdbs = FOLDSEEK_PREPARE_QUERIES.out.design_chains
        ch_foldseek_meta = Channel.of([id: 'bindcraft_foldseek'])

        FOLDSEEK_SEARCH(ch_foldseek_pdbs, ch_foldseek_meta)

        FOLDSEEK_SEARCH.out.tsv.subscribe { f -> }
    }

    emit:
    final_stats = ch_final_stats_merged
    refold_scores = ch_refold_scores
    foldseek_tsv = params.do_foldseek ? FOLDSEEK_SEARCH.out.tsv : Channel.empty()
    foldseek_tsv_annotated = params.do_foldseek ? FOLDSEEK_SEARCH.out.tsv_annotated : Channel.empty()
    foldseek_html = params.do_foldseek ? FOLDSEEK_SEARCH.out.html : Channel.empty()
}
