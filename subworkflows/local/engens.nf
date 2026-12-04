/*
ENGENS_CLUSTER: conformational clustering of predicted structures from fold.nf.

Takes a channel of [meta, structure_files] (already uniquely named), stages
them if needed, and renders assets/engens/engens-analysis.qmd to
results/engens/<id>/clusters.html with representative PDBs under
clustering/<featurizer>/<gmm|km|hdbscan>/conformations/
(e.g. residue_mindist, backbone_torsions-residue_mindist).
*/

include { ENGENS_STAGE_STRUCTURE } from '../../modules/local/engens/engens_stage_structure'
include { ENGENS } from '../../modules/local/engens/engens_cluster'
include { foldNamingAf2Prefix; foldNamingFlatPrefix; foldNamingProtenixSeedBit } from '../../modules/local/fold/common/fold_naming'

// Filter a prediction emit (often a nested directory dump) down to the
// structure files that fold.nf also publishes into fold/predictions/.
include { foldParams } from '../../modules/local/fold/common/fold_params'

def engensStructurePaths(files) {
    def list = (files instanceof List) ? files.flatten() : [files]
    def no_relax = foldParams(params, 'af2_no_relax') instanceof Boolean \
        ? foldParams(params, 'af2_no_relax') \
        : foldParams(params, 'af2_no_relax').toString().toBoolean()
    def keep_best = foldParams(params, 'af2_keep_models') == 'best'
    return list.findAll { f ->
        def bn = f.getName().toString()
        if (!(bn ==~ /.*\.(cif|pdb)$/) || (bn ==~ /.*empty\.(cif|pdb)$/)) {
            return false
        }
        // AF2: match the flat fold/predictions/ publish selection.
        if (bn ==~ /relaxed_model_.*\.cif/) {
            return !no_relax
        }
        if (bn ==~ /unrelaxed_model_.*\.cif/) {
            return no_relax && !keep_best
        }
        if (bn == 'ranked_0.cif') {
            return no_relax && keep_best
        }
        // Boltz: <id>_model_N.cif|pdb
        if (bn ==~ /.*_model_\d+\.(cif|pdb)/ && !(bn ==~ /.*_sample.*/)) {
            return true
        }
        // RF3 / AF3: *_sample-N_model.cif
        if (bn ==~ /.*_sample-\d+_model\.cif/) {
            return true
        }
        // OpenFold3: *_seed_S_sample_N_model.cif
        if (bn ==~ /.*_seed_\d+_sample_\d+_model\.cif/) {
            return true
        }
        // Protenix: *_sample_N.cif
        if (bn ==~ /.*_sample_\d+\.cif/) {
            return true
        }
        return false
    }
}

// Collision-free basename matching fold/predictions/ publish naming
// (includes _msa<depth> when --msa_subsample fans out depth jobs).
def engensUniqueName(meta, path) {
    def bn = path.getName().toString()
    def msa_bit = meta.msa_depth_tag ? "_msa${meta.msa_depth_tag}" : ''
    // Build names from fold_naming so EnGens staged names always equal the
    // fold/predictions/ flat-gather names (a bespoke af2_${meta.id} prefix here
    // ignored meta.af2_tool, so --methods af2,af2_mono on a monomer collided).
    if (bn ==~ /relaxed_model_.*\.cif/ || bn ==~ /unrelaxed_model_.*\.cif/ || bn == 'ranked_0.cif') {
        return "${foldNamingAf2Prefix(meta)}${bn}"
    }
    if (bn ==~ /.*_model_\d+\.(cif|pdb)/ && !(bn ==~ /.*_sample.*/)) {
        return "${foldNamingFlatPrefix('boltz', meta)}${bn}"
    }
    if (bn ==~ /.*_sample-\d+_model\.cif/) {
        def tool = meta.fold_tool == 'af3' ? 'af3' : 'rf3'
        return "${foldNamingFlatPrefix(tool, meta)}${bn}"
    }
    if (bn ==~ /.*_seed_\d+_sample_\d+_model\.cif/) {
        // OpenFold3, Chai-1 and ESMFold2 share this naming, so meta.fold_tool separates them.
        def tool = meta.fold_tool ?: 'openfold3'
        return "${foldNamingFlatPrefix(tool, meta)}${bn}"
    }
    if (bn ==~ /.*_sample_\d+\.cif/) {
        return "${foldNamingFlatPrefix('protenix', meta)}${foldNamingProtenixSeedBit(path)}${bn}"
    }
    def batch = meta.fold_batch != null ? "_batch${meta.fold_batch}" : ''
    return "${meta.id}${batch}${msa_bit}_${bn}"
}

workflow ENGENS_CLUSTER {
    take:
    ch_predictions // tuple(meta, path|list) - mixed method prediction emits

    main:
    // Flatten -> filter to structures -> rename uniquely -> group by target id.
    ch_named = ch_predictions
        .flatMap { meta, files ->
            engensStructurePaths(files).collect { f ->
                [meta.id.toString(), engensUniqueName(meta, f), f]
            }
        }

    ENGENS_STAGE_STRUCTURE(ch_named)

    ch_grouped = ENGENS_STAGE_STRUCTURE.out.staged
        .groupTuple()
        .map { id, paths -> [[id: id], paths] }

    ch_qmd = Channel.value(file("${projectDir}/assets/engens/engens-analysis.qmd"))
    // ENGENS superimposes each conformations group in the report itself
    // (the qmd calls bin/rmsd4all.py), so the published clustering/ tree and
    // the overlay viewers already share one frame.
    ENGENS(ch_qmd, ch_grouped)

    emit:
    report = ENGENS.out.report
    clustering = ENGENS.out.clustering
}
