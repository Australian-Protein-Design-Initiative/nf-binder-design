#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

/*
Inverse folding workflow (--method inverse_fold), optionally refolded against
the input structure with RMSD and DockQ.

Usage via main.nf:
  nextflow run main.nf --method inverse_fold --input_pdbs 'input/*.pdb' \
      --pmpnn_design_chains B --pmpnn_num_seq_per_target 8 \
      --refold_with boltz -profile local
*/

// Entrypoint defaults live in conf/inverse_fold.config (conditionally included
// by nextflow.config), refold knobs in conf/refold.config, and fold-stack
// engine defaults in conf/refold_fold_stack.config.

include { INVERSE_FOLD as INVERSE_FOLD_CORE } from '../subworkflows/local/inverse_fold'
include { FOLD_PULLDOWN_CORE } from '../subworkflows/local/fold_pulldown_core'
include { FOLD as FOLD_COMPLEX } from '../subworkflows/local/fold'
include { COMPARE_TO_REFERENCE } from '../subworkflows/local/compare_to_reference'
include { COMPARE_WHOLE_STRUCTURE } from '../modules/local/inverse_fold/compare_whole_structure'
include { REFOLD_SAMPLE_SCORES } from '../modules/local/refold/refold_sample_scores'
include { INVERSE_FOLD_COMBINE_SCORES } from '../modules/local/inverse_fold/inverse_fold_combine_scores'
include { INVERSE_FOLD_FOLD_SCORES } from '../modules/local/inverse_fold/inverse_fold_fold_scores'
include {
    inverseFoldEngines
    inverseFoldStripStructureExt
    inverseFoldValidate
    inverseFoldVariants
} from '../modules/local/inverse_fold/inverse_fold_utils'
include { pmpnnParamSet } from '../modules/local/inverse_fold/proteinmpnn_utils'
include { rfd4ifDesignChains } from '../modules/local/inverse_fold/rfd4_if_utils'
include { checkRefoldParamRenames; refoldEngines } from '../modules/local/common/refold_select_utils'
include { helpSection } from '../modules/local/common/help_sections'
include { foldIdsValidateFoldIds } from '../modules/local/fold/common/fold_ids'
include { foldNamingTaskSamples } from '../modules/local/fold/common/fold_naming'
include { foldValidationValidate } from '../modules/local/fold/common/fold_validation'
include { foldParams } from '../modules/local/fold/common/fold_params'

/**
 * Inspect distinct protein chain IDs in model 0 of a PDB (or .pdb.gz) at launch
 * time so foldValidationValidate knows whether inputs are multimers.
 */
List<String> inverseFoldPdbChains(pathObj) {
    def chains = [] as LinkedHashSet
    def f = (pathObj instanceof File) ? pathObj : pathObj.toFile()
    def isGz = f.name.toLowerCase().endsWith('.gz')
    def stream = isGz
        ? new java.util.zip.GZIPInputStream(new java.io.FileInputStream(f))
        : new java.io.FileInputStream(f)
    def reader = new java.io.BufferedReader(new java.io.InputStreamReader(stream, 'UTF-8'))
    reader.withCloseable { r ->
        def lines = r.readLines()
        def stop = false
        lines.each { line ->
            if (stop) {
                return
            }
            if (line.startsWith('ENDMDL')) {
                stop = true
                return
            }
            if (line.startsWith('ATOM  ') && line.length() > 21) {
                def cid = line.substring(21, 22).trim()
                if (cid) {
                    chains << cid
                }
            }
        }
    }
    return chains.toList()
}

workflow INVERSE_FOLD {

    main:

    if (params.help || params.input_pdbs == false) {
        log.info(
            """
        ==================================================================
        INVERSE FOLD WORKFLOW (ProteinMPNN / RFD4-Proteina + optional refold)
        ==================================================================

        Design sequences for one or more PDB backbones across one or more
        inverse-folding engines and weight variants, then optionally refold
        every design and score RMSD (and DockQ in binder mode) against the
        input structure.

        ${helpSection('DESIGN - inverse folding')}

        Engine registry (--inverse_fold_with):
            proteinmpnn   [implemented] Kuhlman-Lab/proteinmpnn (vanilla, soluble, ca, hyper, custom)
            rfd4_proteina [implemented] RFD4-Proteina, generation=inverse_folding (GPU)
            ligandmpnn    [reserved]    not yet implemented
            boltzgen_if   [reserved]    not yet implemented

        Required arguments:
            --input_pdbs                      Single .pdb/.pdb.gz file, glob, or directory
            plus one design specification, for the engine(s) selected:
            --pmpnn_design_chains             Chain ID(s) to redesign, e.g. 'B' or 'A,B'
            --pmpnn_designable_res            Explicit residue ranges, e.g. 'B1-B60'
            --pmpnn_json_flags                Path to a generate_json.py @flags file
            --pmpnn_res_specs_json            Pre-built proteinmpnn_res_specs.json
            --rfd4if_design_chains            Chain ID(s) to redesign [default: every chain]
            --refold_binder_chain             Binder chain ID (also supplies design spec when alone)

        Engine & variant fan-out:
            --inverse_fold_with               Comma list of engines [default: ${params.inverse_fold_with}]
            --pmpnn_preset                    vanilla|soluble|ca|hyper (comma list) [default: vanilla]
            --pmpnn_weights_noise             002|010|020|030 (comma list) [default: 020]
            --pmpnn_model_name                Explicit allowlisted model(s), e.g. s_48_020,v_48_030
            --pmpnn_weights                   External checkpoint(s): [label=]/path/to/weights.pt

        ProteinMPNN sampling:
            --pmpnn_num_seq_per_target        Sequences per temperature [default: ${params.pmpnn_num_seq_per_target}]
            --pmpnn_batch_size                Batch size (must be <= num_seq_per_target) [default: ${params.pmpnn_batch_size}]
            --pmpnn_sampling_temp             Space-separated temperatures, e.g. '0.1 0.2' [default: ${params.pmpnn_sampling_temp}]
            --pmpnn_backbone_noise            Gaussian noise on backbone atoms (A) [default: ${params.pmpnn_backbone_noise}]
            --pmpnn_global_omit_AAs           Amino acids to omit; use 'X' to allow cysteine [default: ${params.pmpnn_global_omit_AAs}]
            --pmpnn_default_design_setting    all|all-hydphob|all-hydphil|all-CLD|L+polar [default: ${params.pmpnn_default_design_setting}]
            --pmpnn_symmetric_res             Symmetric residue groups, e.g. 'A1-A5:B1-B5'
            --pmpnn_cluster_center            Seed residues for mutation clusters
            --pmpnn_cluster_radius            Cluster radius in A [default: ${params.pmpnn_cluster_radius}]
            --pmpnn_destabilize               Invert AA probabilities [default: ${params.pmpnn_destabilize}]
            --pmpnn_bias_AA_dict              Path to global AA bias JSON
            --pmpnn_bias_by_res_dict          Path to per-residue bias JSON
            --pmpnn_dump_probs                Save averaged probability .npz and .png heatmap [default: ${params.pmpnn_dump_probs}]
            --pmpnn_probs_cmap                Matplotlib colormap for heatmap [default: ${params.pmpnn_probs_cmap}]
            --pmpnn_af2_formatted_output      Write AF2-formatted .csv [default: ${params.pmpnn_af2_formatted_output}]
            --pmpnn_flags                     Path to a run_protein_mpnn.py @flags file
            --pmpnn_extra_args                Extra flags appended to run_protein_mpnn.py

        RFD4-Proteina sampling (--inverse_fold_with rfd4_proteina):
            --rfd4if_n_designs                Designs per input structure [default: ${params.rfd4if_n_designs}]
            --rfd4if_batch_size               Designs sampled in parallel on the GPU [default: ${params.rfd4if_batch_size}]
            --rfd4if_seed                     Random seed [default: ${params.rfd4if_seed}]
            --rfd4if_omit_cys                 Forbid cysteine in designed chains [default: ${params.rfd4if_omit_cys}]
            --rfd4if_tsr_k                    Sequence temperature; lower is hotter [container default: 4]
            --rfd4if_tsr_sigma                Secondary temperature control [container default: 12]
            --rfd4if_nsteps                   Integration steps [container default: 60]
            --rfd4if_recycle_strategy         Trunk recycle schedule [default: ${params.rfd4if_recycle_strategy}]
            --rfd4if_compile_lengths          torch.compile token buckets [default: ${params.rfd4if_compile_lengths}]
            --rfd4if_num_workers              Dataloader workers [default: ${params.rfd4if_num_workers}]
            --rfd4if_extra_args               Extra Hydra key=value overrides for rfd4-generate

        ${helpSection('REFOLDING - optional validation')}

            Every fold-stack flag carries the refold_ prefix here and the unprefixed
            spelling is not read (passing one fails the run with the name to use):
            --refold_with                     Comma list of refold engines (e.g. boltz,rf3,af2,esmfold2) [default: off]
            --refold_binder_chain             Override binder chain ID [default: from design spec]
            --refold_target_chain             Override target chain ID [default: remaining fixed chain]
            --refold_dockq                    Compute measured DockQ in binder mode [default: ${params.refold_dockq}]
            --fold_include_native             Also fold native sequence once per input PDB [default: ${params.fold_include_native}]
            --refold_n_predictions            Refold samples per design per engine [default: ${foldParams(params, 'n_predictions')}]
            --refold_msa_method               jackhmmer_af2|mmseqs2_colabfold [default: ${foldParams(params, 'msa_method')}]
            --refold_create_target_msa        Search target MSA once (binder mode) [default: ${foldParams(params, 'create_target_msa')}]
            --refold_create_binder_msa        Search binder MSA [default: ${foldParams(params, 'create_binder_msa')}]
            --refold_target_msa               Precomputed target A3M (binder mode)
            --refold_use_msa_server           Let the engine fetch its own MSA [default: ${foldParams(params, 'use_msa_server')}]
            --refold_use_remote_server        Query the ColabFold API rather than searching locally [default: ${foldParams(params, 'use_remote_server')}]
            --refold_templates                Template structures (.pdb/.cif dir or glob)
            --refold_binder_templates         Match templates to the binder chain too [default: ${foldParams(params, 'binder_templates')}]
            --refold_output_rmsd_aligned      Keep superimposed structures from RMSD comparisons [default: ${foldParams(params, 'output_rmsd_aligned')}]
            --refold_consensus_metric         Metric used for ranking [default: ${foldParams(params, 'consensus_metric')}]
            --refold_fold_seed_list           Give engines that take a seed list every seed in one job [default: ${foldParams(params, 'fold_seed_list')}]
            Plus --refold_<engine>_* engine flags (see --method rfd --help for the full list).

        ${helpSection('SITE CONFIGURATION')}

            Shared with --method fold, and not knobs on any one step: the AlphaFold
            database and weights locations (--af2_db_path, --af2_data_dir,
            --af2_*_subpath, --af3_model_dir, --af3_db_dir, --esmfold2_weights_dir),
            ColabFold DBs (--uniref30, --colabfold_envdb), the kernel caches,
            --af3_flash_attention, --esmfold2_kernel_backend and --boltz_num_workers.
            See --method fold --help for those.

            --outdir                          Output directory [default: ${params.outdir}]

        Examples:
            # Inverse fold chain B with default ProteinMPNN v_48_020
            nextflow run main.nf --method inverse_fold --input_pdbs complex.pdb \\
                --pmpnn_design_chains B --pmpnn_num_seq_per_target 8 -profile local

            # Multi-variant fan-out + Boltz-2 refold with RMSD and DockQ
            nextflow run main.nf --method inverse_fold --input_pdbs complex.pdb \\
                --pmpnn_design_chains B --pmpnn_preset soluble,hyper \\
                --pmpnn_num_seq_per_target 8 --refold_with boltz -profile local

            # RFD4-Proteina inverse folding of chain B, alongside ProteinMPNN
            nextflow run main.nf --method inverse_fold --input_pdbs complex.pdb \\
                --inverse_fold_with proteinmpnn,rfd4_proteina \\
                --pmpnn_design_chains B --rfd4if_design_chains B \\
                --pmpnn_num_seq_per_target 8 --rfd4if_n_designs 8 -profile local

        """.stripIndent()
        )
        exit(1)
    }

    // Resolve --input_pdbs (single file, glob, or directory), rejecting mmCIF clearly.
    raw_spec = params.input_pdbs.toString()
    given = file(raw_spec)
    resolved_paths = []
    if (!(given instanceof List) && given.isDirectory()) {
        cif_files = file("${raw_spec}/*.{cif,mmcif,cif.gz,mmcif.gz}")
        cif_list = (cif_files instanceof List) ? cif_files : [cif_files]
        real_cifs = cif_list.findAll { it.exists() }
        if (real_cifs) {
            error(
                "inverse_fold: directory '${raw_spec}' contains mmCIF file(s) " +
                "(${real_cifs.collect { it.name }.join(', ')}). --input_pdbs is PDB-only, because " +
                'the input doubles as the reference structure every refold is compared against; ' +
                'convert to .pdb first (e.g. with bin/structure_to_pdb.py).'
            )
        }
        pdbs = file("${raw_spec}/*.{pdb,pdb.gz}")
        resolved_paths = (pdbs instanceof List) ? pdbs : [pdbs]
    }
    else {
        resolved_paths = (given instanceof List) ? given : [given]
    }

    input_paths = resolved_paths.findAll { it.exists() }.sort { it.name }
    if (!input_paths) {
        error("inverse_fold: no PDB files found for --input_pdbs '${raw_spec}'")
    }

    bad_format = input_paths.findAll { f ->
        def lname = f.name.toLowerCase()
        !(lname.endsWith('.pdb') || lname.endsWith('.pdb.gz'))
    }
    if (bad_format) {
        error(
            "inverse_fold: unsupported structure format (${bad_format.collect { it.name }.join(', ')}). " +
            '--input_pdbs accepts .pdb and .pdb.gz only; convert .cif/.mmcif files ' +
            'with bin/structure_to_pdb.py first.'
        )
    }

    struct_ids = input_paths.collect { f -> inverseFoldStripStructureExt(f.name) }
    id_errors = foldIdsValidateFoldIds(struct_ids)
    struct_ids.each { sid ->
        if (sid.contains('_and_')) {
            id_errors << (
                "input structure basename '${sid}' contains '_and_', which is reserved as " +
                'the pulldown pair separator - rename the input file'
            )
        }
    }
    if (id_errors) {
        error("inverse_fold: ${id_errors.join('\ninverse_fold: ')}")
    }

    if_validation = inverseFoldValidate(params)
    if_errors = if_validation[0]
    if_warnings = if_validation[1]
    if_warnings.each { log.warn("inverse_fold: ${it}") }
    if (if_errors) {
        error("inverse_fold: ${if_errors.join('\ninverse_fold: ')}")
    }

    engines = inverseFoldEngines(params)
    variants = inverseFoldVariants(params, engines)
    checkRefoldParamRenames(params, 'inverse_fold')
    refold_engines = refoldEngines(params, 'inverse_fold', log)

    if (refold_engines) {
        chain_sets = input_paths.collect { f -> inverseFoldPdbChains(f) }
        has_multimer = chain_sets.any { it.size() > 1 }
        // pulldown tells foldValidationValidate whether every multimer goes through
        // FOLD_PULLDOWN_CORE (which builds AF2 multimer MSAs itself and never pairs
        // across chains). A mixed run of 2-chain binder complexes + 1-chain monomers
        // still has no FOLD_COMPLEX multimer, whereas any 3+ chain input or 2-chain
        // all-designable input does.
        pmpnn_design_chains_list = (('proteinmpnn' in engines) && pmpnnParamSet(params.pmpnn_design_chains))
            ? params.pmpnn_design_chains.toString().split(',').collect { it.trim() }.findAll { it }
            : []
        rfd4_design_chains_list = ('rfd4_proteina' in engines) ? rfd4ifDesignChains(params) : []
        design_chains_list = (pmpnn_design_chains_list + rfd4_design_chains_list).unique()
        explicit_pair = pmpnnParamSet(params.refold_binder_chain) || pmpnnParamSet(params.refold_target_chain)
        is_binder_spec = explicit_pair || design_chains_list.size() == 1 || pmpnnParamSet(params.pmpnn_designable_res)
        has_binder_mode = chain_sets.any { cs -> cs.size() == 2 && is_binder_spec }
        has_whole_multimer = chain_sets.any { cs -> cs.size() > 2 || (cs.size() == 2 && !is_binder_spec) }
        likely_binder_mode = has_binder_mode && !has_whole_multimer

        rf_validation = foldValidationValidate(params, refold_engines, [
            hasMultimer: has_multimer,
            pulldown   : likely_binder_mode,
            af2DbPath  : params.af2_db_path,
        ])
        rf_errors = rf_validation[0]
        rf_warnings = rf_validation[1]
        rf_warnings.each { log.warn("inverse_fold: ${it}") }
        if (rf_errors) {
            error("inverse_fold: ${rf_errors.join('\ninverse_fold: ')}")
        }
    }

    ch_structures = Channel.fromList(input_paths).map { f ->
        tuple([id: inverseFoldStripStructureExt(f.name)], f)
    }

    INVERSE_FOLD_CORE(
        ch_structures,
        variants,
        params.refold_binder_chain,
        params.refold_target_chain,
        params.refold_target_id,
        '',
    )

    ch_fold_scores = Channel.empty()
    ch_predictions = Channel.empty()
    ch_rmsd = Channel.empty()
    ch_combined_scores = Channel.empty()

    if (refold_engines) {
        empty_stub = file("${projectDir}/assets/dummy_files/empty")

        // --- Binder mode (1 target chain + 1 binder chain) ---
        ch_binders = INVERSE_FOLD_CORE.out.binders
        ch_target = INVERSE_FOLD_CORE.out.target

        ch_pulldown_template_src = foldParams(params, 'binder_templates')
            ? ch_target.map { _m, f -> f }.mix(ch_binders.map { _m, f -> f })
            : ch_target.map { _m, f -> f }

        FOLD_PULLDOWN_CORE(
            ch_target,
            ch_binders,
            refold_engines,
            foldParams(params, 'msa_method'),
            ch_pulldown_template_src,
            Channel.value(file("${projectDir}/assets/dummy_files/no_fold_spec.json")),
        )

        ch_binder_refs = ch_binders.map { meta, _fasta ->
            tuple(meta.id, meta.source_pdb, [meta.binder_chain], [meta.target_chain])
        }
        COMPARE_TO_REFERENCE(
            FOLD_PULLDOWN_CORE.out.predictions,
            ch_binder_refs,
            params.refold_publish_dir,
            'rmsd.tsv',
            false,
        )

        // --- Whole-structure mode (monomer, all-designable, or 3+ chains) ---
        ch_whole = INVERSE_FOLD_CORE.out.sequences
            .filter { meta, _fasta -> meta.refold_mode == 'whole' }

        // 'whole' rather than '': FOLD_PULLDOWN_CORE already folds with an unlabelled
        // FOLD_PREDICT, and both publish into the same refold directory, so without a
        // label the two fold_scores.tsv files overwrite each other in a run that holds
        // both kinds of input.
        FOLD_COMPLEX(
            ch_whole,
            refold_engines,
            foldParams(params, 'msa_method'),
            'whole',
            !foldParams(params, 'create_binder_msa'),
            // Inverse folding redesigns sequence on a given backbone; the fold here is
            // of those sequences, with no assembly to overlay.
            Channel.value(file("${projectDir}/assets/dummy_files/no_fold_spec.json")),
        )

        ch_whole_models = FOLD_COMPLEX.out.predictions.flatMap { meta, files ->
            foldNamingTaskSamples(meta, files, foldParams(params, 'af2_no_relax')).collect { s ->
                tuple(
                    [
                        id         : meta.id.toString(),
                        fold_tool  : meta.fold_tool,
                        fold_batch : meta.fold_batch ?: 1,
                        fold_sample: s.sample,
                    ],
                    [s.model],
                )
            }
        }

        ch_whole_refs = ch_whole.map { meta, _fasta -> tuple(meta.id.toString(), meta.source_pdb) }
        ch_whole_compare_in = ch_whole_models
            .map { meta, models -> tuple(meta.id, meta, models) }
            .combine(ch_whole_refs, by: 0)
            .map { _id, meta, models, ref_pdb -> tuple(meta, ref_pdb, models) }

        COMPARE_WHOLE_STRUCTURE(ch_whole_compare_in)

        ch_whole_rmsd = COMPARE_WHOLE_STRUCTURE.out.rmsd
            .map { _meta, tsv -> tsv }
            .collectFile(
                name: 'rmsd_whole.tsv',
                storeDir: "${params.outdir}/${params.refold_publish_dir}",
                keepHeader: true,
                skip: 1,
            )

        ch_predictions = FOLD_PULLDOWN_CORE.out.predictions.mix(FOLD_COMPLEX.out.predictions)
        ch_rmsd = COMPARE_TO_REFERENCE.out.table.mix(ch_whole_rmsd)

        // collect() before REFOLD_SAMPLE_SCORES, not mix(): the process takes one
        // scores table, so two emissions would run it (and the combine below) twice
        // over half the designs each, publishing both results to the same filename.
        INVERSE_FOLD_FOLD_SCORES(
            FOLD_PULLDOWN_CORE.out.scores.mix(FOLD_COMPLEX.out.scores).collect(sort: true)
        )
        ch_fold_scores = INVERSE_FOLD_FOLD_SCORES.out.scores

        REFOLD_SAMPLE_SCORES(
            ch_fold_scores,
            ch_rmsd.collect(sort: true).ifEmpty([empty_stub]),
            Channel.value([empty_stub]),
        )

        INVERSE_FOLD_COMBINE_SCORES(
            INVERSE_FOLD_CORE.out.scores,
            REFOLD_SAMPLE_SCORES.out.scores,
            'inverse-fold',
        )
        ch_combined_scores = INVERSE_FOLD_COMBINE_SCORES.out.scores
    }

    emit:
    sequences       = INVERSE_FOLD_CORE.out.sequences
    scores          = INVERSE_FOLD_CORE.out.scores
    fold_scores     = ch_fold_scores
    predictions     = ch_predictions
    rmsd            = ch_rmsd
    combined_scores = ch_combined_scores
}
