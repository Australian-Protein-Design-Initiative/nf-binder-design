/*
Engine-agnostic registry, variant fan-out, design ID minting, publishing subdir
resolution, and parameter validation for --method inverse_fold.

Strict-syntax safe: no classes, no @Field, no switch, no classic for/while.
*/

include { pmpnnBuildArgs; pmpnnParamSet; pmpnnValidate; pmpnnVariants } from './proteinmpnn_utils'
include { rfd4ifValidate; rfd4ifVariants } from './rfd4_if_utils'

def inverseFoldEngineRegistry() {
    return [
        proteinmpnn  : [code: 'pmpnn', prefix: 'pmpnn_', implemented: true],
        rfd4_proteina: [code: 'rfd4', prefix: 'rfd4if_', implemented: true],
        ligandmpnn   : [code: 'lmpnn', prefix: 'lmpnn_', implemented: false],
        boltzgen_if  : [code: 'bzgnif', prefix: 'bzgnif_', implemented: false],
    ]
}

List<String> inverseFoldEngines(Map params) {
    def registry = inverseFoldEngineRegistry()
    def raw = params.inverse_fold_with
    if (!pmpnnParamSet(raw)) {
        throw new IllegalArgumentException(
            '--inverse_fold_with must name at least one engine ' +
            "(implemented: ${registry.findAll { _k, v -> v.implemented }.keySet().join(', ')})"
        )
    }
    def parsed = raw.toString().split(',').collect { it.trim().toLowerCase() }.findAll { it }.unique()
    if (!parsed) {
        throw new IllegalArgumentException('--inverse_fold_with must name at least one engine')
    }
    parsed.each { name ->
        if (!registry.containsKey(name)) {
            throw new IllegalArgumentException(
                "Unknown --inverse_fold_with engine '${name}' (valid: ${registry.keySet().join(', ')})"
            )
        }
        if (!registry[name].implemented) {
            throw new IllegalArgumentException(
                "--inverse_fold_with engine '${name}' is reserved and not yet implemented " +
                "(implemented: ${registry.findAll { _k, v -> v.implemented }.keySet().join(', ')})"
            )
        }
    }
    return parsed
}

List<Map> inverseFoldVariants(Map params, List<String> engines) {
    List<Map> all = []
    engines.each { eng ->
        if (eng == 'proteinmpnn') {
            def pVars = pmpnnVariants(params)
            pVars.each { v ->
                def built = pmpnnBuildArgs(params, v)
                all << (v + [
                    json_args      : built.json_args,
                    mpnn_args      : built.mpnn_args,
                    design_chains  : built.design_chains,
                    probs_cmap     : params.pmpnn_probs_cmap ?: 'Reds',
                    res_specs_json : pmpnnParamSet(params.pmpnn_res_specs_json) ? params.pmpnn_res_specs_json.toString() : null,
                    json_flags     : pmpnnParamSet(params.pmpnn_json_flags) ? params.pmpnn_json_flags.toString() : null,
                    mpnn_flags     : pmpnnParamSet(params.pmpnn_flags) ? params.pmpnn_flags.toString() : null,
                    bias_aa_dict   : pmpnnParamSet(params.pmpnn_bias_AA_dict) ? params.pmpnn_bias_AA_dict.toString() : null,
                    bias_by_res_dict: pmpnnParamSet(params.pmpnn_bias_by_res_dict) ? params.pmpnn_bias_by_res_dict.toString() : null,
                ])
            }
        }
        else if (eng == 'rfd4_proteina') {
            all.addAll(rfd4ifVariants(params))
        }
        else {
            throw new IllegalArgumentException("Engine '${eng}' has no variant resolver implemented")
        }
    }
    def seen = [] as Set
    all.each { v ->
        def key = "${v.engine}:${v.variant}"
        if (seen.contains(key)) {
            throw new IllegalArgumentException(
                "Duplicate variant '${v.variant}' for engine '${v.engine}'"
            )
        }
        seen << key
    }
    // --fold_include_native is a property of the run, not of an engine; the native row is
    // then deduplicated down to one variant in inverseFoldPrepareVariants.
    def includeNative = (params.fold_include_native == true || params.fold_include_native?.toString()?.equalsIgnoreCase('true'))
    return all.collect { v -> v + [include_native: includeNative] }
}

String inverseFoldStripStructureExt(String filename) {
    def base = filename.toString().replaceFirst(/^.*\//, '')
    if (base.toLowerCase().endsWith('.pdb.gz')) {
        return base.substring(0, base.length() - 7)
    }
    if (base.toLowerCase().endsWith('.pdb')) {
        return base.substring(0, base.length() - 4)
    }
    return base.replaceFirst(/\.[^.]+$/, '')
}

String inverseFoldDesignId(String structure, String code, String variant, def ix) {
    if (!structure || !structure.trim()) {
        throw new IllegalArgumentException('Structure name must not be empty')
    }
    if (structure.contains('_and_')) {
        throw new IllegalArgumentException(
            "Input structure basename '${structure}' contains '_and_', which is reserved as " +
            'the pulldown pair separator - rename the input file'
        )
    }
    def sanStruct = structure.replaceAll(/[^a-zA-Z0-9_.-]/, '_')
    return "${sanStruct}__${code}-${variant}__${ix}".toString()
}

String inverseFoldPublishSubdir(String publishBase, String engine, String variant, int nVariants) {
    def base = (publishBase && publishBase.trim()) ? publishBase.trim() : 'inverse-fold'
    return (nVariants > 1) ? "${base}/${engine}/${variant}".toString() : "${base}/${engine}".toString()
}

/**
 * Validate a caller-supplied variant list and attach publish_subdir and
 * deduplicated include_native flags for INVERSE_FOLD.
 */
List<Map> inverseFoldPrepareVariants(def variantsRaw, String publishBase) {
    if (!variantsRaw || !(variantsRaw instanceof List) || variantsRaw.isEmpty()) {
        throw new IllegalArgumentException('INVERSE_FOLD: variants must be a non-empty list')
    }
    def registry = inverseFoldEngineRegistry()
    def seen = [] as Set
    def countsByEngine = [:].withDefault { 0 }

    variantsRaw.each { v ->
        def eng = v.engine?.toString()
        def varLabel = v.variant?.toString()
        if (!eng || !registry.containsKey(eng) || !registry[eng].implemented) {
            throw new IllegalArgumentException("INVERSE_FOLD: unsupported or unimplemented engine '${eng}'")
        }
        if (!varLabel) {
            throw new IllegalArgumentException("INVERSE_FOLD: variant entry for engine '${eng}' is missing a 'variant' label")
        }
        def key = "${eng}:${varLabel}"
        if (seen.contains(key)) {
            throw new IllegalArgumentException("INVERSE_FOLD: duplicate variant '${varLabel}' for engine '${eng}'")
        }
        seen << key
        countsByEngine[eng] = countsByEngine[eng] + 1
    }

    def idx = 0
    return variantsRaw.collect { v ->
        def eng = v.engine.toString()
        def code = v.code ? v.code.toString() : registry[eng].code.toString()
        def prepared = v + [
            engine        : eng,
            code          : code,
            publish_subdir: inverseFoldPublishSubdir(publishBase, eng, v.variant.toString(), countsByEngine[eng] as int),
            include_native: (idx == 0) && (v.include_native == true),
        ]
        idx += 1
        return prepared
    }
}

List inverseFoldValidate(Map params) {
    def errors = []
    def warnings = []
    def registry = inverseFoldEngineRegistry()

    if (params.containsKey('methods') && pmpnnParamSet(params.methods)) {
        errors << (
            '--method inverse_fold uses --refold_with to select refold engines, not --methods ' +
            "(got --methods '${params.methods}')."
        )
    }

    def engines = []
    try {
        engines = inverseFoldEngines(params)
    }
    catch (IllegalArgumentException e) {
        errors << e.message
    }

    // Warn when parameters belonging to an unselected engine are explicitly set.
    // Only reserved engines are checked: they declare no defaults, so a value present in
    // params can only have come from the command line. An implemented engine's parameters
    // all carry a default from conf/inverse_fold.config, which is indistinguishable here
    // from a value the user typed, so scanning those would warn on every run.
    registry.each { engName, info ->
        if (!(engName in engines) && !info.implemented) {
            def prefix = info.prefix as String
            def setKeys = params.keySet().findAll { k ->
                k.toString().startsWith(prefix) && pmpnnParamSet(params[k])
            }.sort()
            if (setKeys) {
                warnings << (
                    "Parameter(s) ${setKeys.collect { '--' + it }.join(', ')} set for engine " +
                    "'${engName}', which is not selected in --inverse_fold_with " +
                    "('${params.inverse_fold_with}')"
                )
            }
        }
    }

    if ('proteinmpnn' in engines) {
        def (pErrs, pWarns) = pmpnnValidate(params)
        errors.addAll(pErrs)
        warnings.addAll(pWarns)
    }

    if ('rfd4_proteina' in engines) {
        def (rErrs, rWarns) = rfd4ifValidate(params)
        errors.addAll(rErrs)
        warnings.addAll(rWarns)
    }

    return [errors, warnings]
}
