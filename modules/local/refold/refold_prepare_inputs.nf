include { foldParams } from '../fold/common/fold_params'

// Extract the target and per-design binder sequences from a set of design complexes,
// as the targets.fasta / binders.fasta pair FOLD_PULLDOWN_CORE takes. One task for
// the whole set, so the target is read once and every design is checked against it.
//
// The binder may be several chains too: binders.fasta then gets one record per binder
// chain per design. The refold folds each design's binder as one assembly, so it reads
// binder_fastas/<design>.fasta, which carries that design's chains in design order -
// record order is what decides chain lettering, so it is fixed by the script rather
// than recovered from record names here. binder_chains.tsv records which design and
// which design chain each record came from, which a bare single-chain record name
// (just the design id) does not say.
//
// The target may be several chains: targets.fasta gets one record per target polymer
// chain and target_chains.tsv says which design chain each record came from, since a
// non-polymer chain (a glycan) has no sequence, which is an error unless
// --refold_drop_unsupported_entities says to refold without it; dropped_chains.txt then
// names what went missing. An engine that reads REFOLD_SPEC's folding spec folds that
// chain anyway, so it counts as missing only for the engines that do not. Downstream
// comparisons superimpose on the chains in target_chains.tsv, not on the ones that
// were asked for.
//
// With --refold_target_fasta the target comes from that file instead, which is how a
// design made against a truncated construct is refolded against the full-length
// protein. The designs' own target is still read, so the script can say whether the
// supplied one contains it.
process REFOLD_PREPARE_INPUTS {
    tag "refold_inputs"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    publishDir path: "${params.outdir}/${params.refold_publish_dir ?: 'refold'}/input", mode: 'copy'

    input:
    // One directory per design rather than one shared one: not every workflow gives its
    // designs distinct filenames. RFdiffusion3 writes every design to model.cif inside
    // its own directory, so staging them side by side fails the task outright with
    // "multiple input files for each of the following file names: designs/model.cif",
    // and anything that deduplicated the names silently would make both designs answer
    // to the id "model".
    path designs, stageAs: 'staged/d*/'
    val design_ids
    val binder_chains
    val target_chains
    val target_id
    // The target to fold against, when it is not the one in the designs. The
    // empty placeholder means "read it back out of the designs", as before.
    path target_fasta
    // The selected engines that do NOT read REFOLD_SPEC's folding spec, so a chain
    // with no FASTA sequence really is absent from what they fold. Empty means every
    // engine in this run carries it, and then nothing is dropped.
    val entities_missing_from
    path spec
    val spec_limited_engines
    path spec_chain_map, stageAs: 'spec_chain_map/*'
    val target_structure_override

    output:
    path 'targets.fasta', emit: targets
    path 'binders.fasta', emit: binders
    path 'target_chains.tsv', emit: target_chains
    path 'binder_chains.tsv', emit: binder_chains
    // One FASTA per design, holding that design's binder chain(s) in design order.
    path 'binder_fastas/*.fasta', emit: binder_fastas
    path 'dropped_chains.txt', emit: dropped_chains

    script:
    // A one-element input arrives as a single Path and a single String, not as lists.
    def design_files = (designs instanceof List) ? designs : [designs]
    def ids = (design_ids instanceof List) ? design_ids : [design_ids]
    if (design_files.size() != ids.size()) {
        throw new IllegalArgumentException(
            "REFOLD_PREPARE_INPUTS got ${design_files.size()} designs and ${ids.size()} ids."
        )
    }
    // prepare_inputs.py names each record after the file it read, so the link name is
    // what ends up in binders.fasta and in every score table downstream. The extension
    // has to survive because that is how the structure's format is recognised.
    def links = [ids, design_files].transpose().collect { id, design ->
        def name = design.name
        def ext = ['.cif.gz', '.mmcif.gz', '.pdb.gz', '.cif', '.mmcif', '.pdb'].find { name.endsWith(it) } ?: ''
        "ln -s '../${design}' 'designs/${id}${ext}'"
    }.join('\n    ')
    def b_list = (binder_chains instanceof List) ? binder_chains : [binder_chains.toString()]
    def t_list = (target_chains instanceof List) ? target_chains : [target_chains.toString()]
    def target_fasta_arg = target_fasta.name == 'no_refold_target.fasta' ? '' : "--target-fasta '${target_fasta}'"
    def missing_list = (entities_missing_from instanceof List) ? entities_missing_from : [entities_missing_from.toString()]
    def limited_list = (spec_limited_engines instanceof List) ? spec_limited_engines : [spec_limited_engines.toString()]
    def spec_arg = spec.name == 'no_fold_spec.json' ? '' : "--spec '${spec}'"
    def chain_map_arg = spec_chain_map.name == 'no_fold_spec.json' ? '' : "--spec-chain-map '${spec_chain_map}'"
    def override_arg = target_structure_override ? '--target-structure-override' : ''
    def drop_unsupported = foldParams(params, 'drop_unsupported_entities') ? 'drop' : 'error'
    """
    set -euo pipefail

    mkdir -p designs
    ${links}

    python ${projectDir}/bin/refold/prepare_inputs.py designs/ \\
        --binder-chain '${b_list.join(',')}' \\
        --target-chain '${t_list.join(',')}' \\
        --target-id '${target_id}' \\
        ${target_fasta_arg} \\
        ${spec_arg} \\
        ${chain_map_arg} \\
        ${override_arg} \\
        --spec-limited-engines '${limited_list.findAll { it }.join(',')}' \\
        --targets-out targets.fasta \\
        --binders-out binders.fasta \\
        --target-chains-out target_chains.tsv \\
        --binder-chains-out binder_chains.tsv \\
        --binder-fasta-dir binder_fastas \\
        --dropped-chains-out dropped_chains.txt \\
        --on-unsupported '${drop_unsupported}' \\
        --entities-missing-from '${missing_list.findAll { it }.join(',')}'
    """
}
