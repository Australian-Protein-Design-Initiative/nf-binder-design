// What a folding spec holds that a FASTA cannot, and which engines can carry it.
//
// The spec is an AlphaFold3 input JSON: a "sequences" list whose entries are keyed by
// entity type ("protein", "dna", "rna", "ligand"), plus "bondedAtomPairs" and per-chain
// "modifications". Everything in it except plain unmodified protein chains is invisible
// to a FASTA, so an engine that folds from the FASTA alone folds a different molecule
// and reports scores that look valid. That is the silent degradation these functions
// exist to make loud.

// The FOLD_PREDICT engines that read the spec. Kept here rather than in refold.nf so
// --method fold and the refold cannot drift apart on which engines carry entities.
def foldSpecEngines() {
    return ['esmfold2', 'esmfold2_fast', 'af3', 'protenix', 'openfold3', 'chai1', 'boltz', 'rf3']
}

// Short descriptions of everything in the spec a FASTA would lose, empty when the spec
// is nothing but unmodified protein chains.
def foldSpecNonProteinEntities(spec_file) {
    // .text rather than .toFile(): a work directory is not always on the default
    // filesystem, and Path.toFile() throws there.
    def spec = new groovy.json.JsonSlurper().parseText(spec_file.text)
    def found = []

    (spec.sequences ?: []).each { entry ->
        entry.each { type, body ->
            def ids = body?.id
            def label = (ids instanceof List) ? ids.join(',') : "${ids}"
            if (type != 'protein') {
                found << "${type} chain ${label}"
            }
            else if (body?.modifications) {
                found << "modified residue(s) on chain ${label}"
            }
        }
    }

    if (spec.bondedAtomPairs) {
        found << "${spec.bondedAtomPairs.size()} covalent bond(s)"
    }

    return found
}

// CLI role flags disambiguating target vs binder chains when overlaying a folding spec.
def foldSpecRoleArgs(Map meta) {
    if (!meta.pred_target_chains || !meta.containsKey('spec_binder_chains')) {
        return ''
    }
    def nTarget = (meta.pred_target_chains as List).size()
    def binderCsv = ((meta.spec_binder_chains ?: []) as List).join(',')
    return "--n-target-chains ${nTarget} --spec-binder-chains '${binderCsv}'"
}

// Translate author chain IDs (e.g. from --binder_chains) to spec label_asym_id values.
def foldSpecMapChains(chain_map_file, List author_chains) {
    if (!author_chains || !chain_map_file || chain_map_file.name == 'no_fold_spec.json') {
        return author_chains.collect { c -> c.toString() }
    }
    def raw = new groovy.json.JsonSlurper().parseText(chain_map_file.text)
    if (!(raw instanceof Map)) {
        return author_chains.collect { c -> c.toString() }
    }
    return author_chains.collectMany { c ->
        def key = c.toString()
        if (!raw.containsKey(key)) {
            if (raw) {
                log.warn("foldSpecMapChains: chain '${key}' not found in spec chain map ${raw.keySet().sort().join(',')}; passing through unchanged")
            }
            return [key]
        }
        def mapped = raw[key]
        return (mapped instanceof List) ? mapped.collect { m -> m.toString() } : [mapped.toString()]
    }.unique()
}
