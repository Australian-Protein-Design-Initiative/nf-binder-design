/*
ProteinMPNN-specific parameter validation, weight/variant resolution, and CLI
argument assembly for Kuhlman-Lab/proteinmpnn @ f24cc02.

Strict-syntax safe: no classes, no @Field, no switch, no classic for/while.
*/

def pmpnnModelNames() {
    return [
        'v_48_002', 'v_48_010', 'v_48_020', 'v_48_030',
        'ca_48_002', 'ca_48_010', 'ca_48_020',
        's_48_002', 's_48_010', 's_48_020', 's_48_030',
    ]
}

def pmpnnHyperCheckpoints() {
    return [
        '002': '/weights/HyperMPNN/v48_002_epoch240_hyper.pt',
        '010': '/weights/HyperMPNN/v48_010_epoch300_hyper.pt',
        '020': '/weights/HyperMPNN/v48_020_epoch300_hyper.pt',
        '030': '/weights/HyperMPNN/v48_030_epoch300_hyper.pt',
    ]
}

boolean pmpnnParamSet(def v) {
    if (v == null || v == false) {
        return false
    }
    def s = v.toString().trim()
    return s && !s.equalsIgnoreCase('false')
}

String pmpnnSanitizeVariantLabel(String raw) {
    return (raw ?: '')
        .toLowerCase()
        .replaceAll(/[^a-z0-9]+/, '-')
        .replaceAll(/^-+|-+$/, '')
}

/**
 * Variant label for an upstream checkpoint name, spelling the weight family out
 * in full: v_48_020 -> vanilla-48-020, s_48_020 -> soluble-48-020,
 * ca_48_020 -> ca-48-020. Both weight selectors (--pmpnn_preset/--pmpnn_weights_noise
 * and --pmpnn_model_name) route through here so the same weights always get the
 * same publish directory and design IDs.
 */
String pmpnnVariantLabelForModel(String modelName) {
    def m = (modelName ?: '').toString().trim().toLowerCase()
    def parts = m.split('_') as List
    if (parts.size() != 3) {
        return pmpnnSanitizeVariantLabel(m)
    }
    def families = [v: 'vanilla', s: 'soluble', ca: 'ca']
    def family = families[parts[0]] ?: parts[0]
    return "${family}-${parts[1]}-${parts[2]}".toString()
}

/**
 * Normalise a single --pmpnn_weights_noise token.
 * Accepts '002'/'010'/'020'/'030' strings as well as integer 2/10/20/30 after
 * Nextflow CLI coercion. Returns null if invalid.
 */
String pmpnnNormalizeNoiseToken(def v) {
    if (!pmpnnParamSet(v)) {
        return null
    }
    def s = v.toString().trim()
    def allowed = ['002', '010', '020', '030'] as Set
    if (allowed.contains(s)) {
        return s
    }
    if (s ==~ /^\d+$/) {
        def i = s.toInteger()
        if (i in [2, 10, 20, 30]) {
            return String.format('%03d', i)
        }
    }
    return null
}

Map pmpnnResolveModel(String presetRaw, def noiseRaw) {
    def preset = (presetRaw ?: '').toString().trim().toLowerCase()
    def noise = pmpnnNormalizeNoiseToken(noiseRaw)
    if (noise == null) {
        throw new IllegalArgumentException(
            "--pmpnn_weights_noise must be one of 002, 010, 020, 030 (got '${noiseRaw}')"
        )
    }

    if (preset == 'vanilla') {
        def name = "v_48_${noise}"
        return [
            engine          : 'proteinmpnn',
            code            : 'pmpnn',
            variant         : pmpnnVariantLabelForModel(name.toString()),
            model_name      : name.toString(),
            checkpoint      : "/weights/ProteinMPNN/${name}.pt".toString(),
            shadow_install  : false,
            external_weights: null,
        ]
    }
    if (preset == 'soluble') {
        def name = "s_48_${noise}"
        return [
            engine          : 'proteinmpnn',
            code            : 'pmpnn',
            variant         : pmpnnVariantLabelForModel(name.toString()),
            model_name      : name.toString(),
            checkpoint      : "/weights/ProteinMPNN/${name}.pt".toString(),
            shadow_install  : false,
            external_weights: null,
        ]
    }
    if (preset == 'ca') {
        if (!(noise in ['002', '010', '020'])) {
            throw new IllegalArgumentException(
                "--pmpnn_preset ca only supports --pmpnn_weights_noise 002, 010, 020 (got '${noiseRaw}')"
            )
        }
        def name = "ca_48_${noise}"
        return [
            engine          : 'proteinmpnn',
            code            : 'pmpnn',
            variant         : pmpnnVariantLabelForModel(name.toString()),
            model_name      : name.toString(),
            checkpoint      : "/weights/ProteinMPNN/${name}.pt".toString(),
            shadow_install  : false,
            external_weights: null,
        ]
    }
    if (preset == 'hyper') {
        def ckpt = pmpnnHyperCheckpoints()[noise]
        return [
            engine          : 'proteinmpnn',
            code            : 'pmpnn',
            variant         : "hyper-${noise}".toString(),
            model_name      : 'v_48_020',
            checkpoint      : ckpt.toString(),
            shadow_install  : true,
            external_weights: null,
        ]
    }

    throw new IllegalArgumentException(
        "--pmpnn_preset must be one of vanilla, soluble, ca, hyper (got '${presetRaw}')"
    )
}

Map pmpnnResolveModelName(String modelNameRaw) {
    def name = (modelNameRaw ?: '').toString().trim()
    if (!(name in pmpnnModelNames())) {
        throw new IllegalArgumentException(
            "--pmpnn_model_name '${name}' is not in the upstream allowlist " +
            "(${pmpnnModelNames().join(', ')})"
        )
    }
    return [
        engine          : 'proteinmpnn',
        code            : 'pmpnn',
        variant         : pmpnnVariantLabelForModel(name.toString()),
        model_name      : name,
        checkpoint      : "/weights/ProteinMPNN/${name}.pt".toString(),
        shadow_install  : false,
        external_weights: null,
    ]
}

Map pmpnnParseWeightsEntry(String entryRaw) {
    def entry = (entryRaw ?: '').toString().trim()
    if (!entry) {
        throw new IllegalArgumentException('--pmpnn_weights contains an empty entry')
    }
    String rawLabel
    String ckptPath
    def eqIdx = entry.indexOf('=')
    if (eqIdx > 0) {
        rawLabel = entry.substring(0, eqIdx).trim()
        ckptPath = entry.substring(eqIdx + 1).trim()
    }
    else {
        ckptPath = entry
        def base = ckptPath.replaceFirst(/^.*\//, '')
        rawLabel = base.replaceFirst(/\.(pt|pth|ckpt)$/, '')
    }
    if (!ckptPath) {
        throw new IllegalArgumentException("--pmpnn_weights entry '${entry}' has an empty path")
    }
    def label = pmpnnSanitizeVariantLabel(rawLabel)
    if (!label) {
        throw new IllegalArgumentException(
            "--pmpnn_weights entry '${entry}' yields an empty variant label; use label=/path/to/weights.pt"
        )
    }
    // No '_and_' guard here: pmpnnSanitizeVariantLabel folds every underscore to a
    // hyphen, so a label can never reintroduce the pulldown pair separator.
    return [
        engine          : 'proteinmpnn',
        code            : 'pmpnn',
        variant         : label,
        model_name      : 'v_48_020',
        checkpoint      : ckptPath,
        shadow_install  : true,
        external_weights: ckptPath,
    ]
}

List<Map> pmpnnVariants(Map params) {
    def presetSet = pmpnnParamSet(params.pmpnn_preset)
    def noiseSet = pmpnnParamSet(params.pmpnn_weights_noise)
    def modelNameSet = pmpnnParamSet(params.pmpnn_model_name)
    def weightsSet = pmpnnParamSet(params.pmpnn_weights)

    def groups = 0
    if (presetSet || noiseSet) {
        groups += 1
    }
    if (modelNameSet) {
        groups += 1
    }
    if (weightsSet) {
        groups += 1
    }
    if (groups > 1) {
        throw new IllegalArgumentException(
            'Choose only one weight selector group: (--pmpnn_preset / --pmpnn_weights_noise), ' +
            '--pmpnn_model_name, or --pmpnn_weights'
        )
    }

    List<Map> variants = []
    if (weightsSet) {
        def entries = params.pmpnn_weights.toString().split(',').collect { it.trim() }.findAll { it }
        variants = entries.collect { e -> pmpnnParseWeightsEntry(e) }
    }
    else if (modelNameSet) {
        def names = params.pmpnn_model_name.toString().split(',').collect { it.trim() }.findAll { it }
        variants = names.collect { n -> pmpnnResolveModelName(n) }
    }
    else {
        def presets = presetSet
            ? params.pmpnn_preset.toString().split(',').collect { it.trim().toLowerCase() }.findAll { it }
            : ['vanilla']
        def noises = noiseSet
            ? params.pmpnn_weights_noise.toString().split(',').collect { it.trim() }.findAll { it }
            : ['020']
        presets.each { p ->
            noises.each { n ->
                variants << pmpnnResolveModel(p, n)
            }
        }
    }

    def seen = [] as Set
    variants.each { v ->
        if (seen.contains(v.variant)) {
            throw new IllegalArgumentException(
                "Duplicate ProteinMPNN variant label '${v.variant}' (two weight selections " +
                'resolve to the same label and would overwrite each other)'
            )
        }
        seen << v.variant
    }
    return variants
}

List pmpnnValidate(Map params) {
    def errors = []
    def warnings = []

    try {
        pmpnnVariants(params)
    }
    catch (IllegalArgumentException e) {
        errors << e.message
    }

    def hasDesignChains = pmpnnParamSet(params.pmpnn_design_chains)
    def hasDesignRes = pmpnnParamSet(params.pmpnn_designable_res)
    def hasJsonFlags = pmpnnParamSet(params.pmpnn_json_flags)
    def hasResSpecs = pmpnnParamSet(params.pmpnn_res_specs_json)
    def hasRefoldBinder = pmpnnParamSet(params.refold_binder_chain)

    if (!hasDesignChains && !hasDesignRes && !hasJsonFlags && !hasResSpecs && !hasRefoldBinder) {
        errors << (
            'ProteinMPNN requires a design specification: set one of --pmpnn_design_chains, ' +
            '--pmpnn_designable_res, --pmpnn_json_flags, --pmpnn_res_specs_json, or --refold_binder_chain'
        )
    }
    if (hasResSpecs && (hasJsonFlags || hasDesignChains || hasDesignRes)) {
        errors << (
            '--pmpnn_res_specs_json skips generate_json.py and cannot be combined with ' +
            '--pmpnn_json_flags, --pmpnn_design_chains, or --pmpnn_designable_res'
        )
    }
    if (hasJsonFlags && (hasDesignChains || hasDesignRes)) {
        errors << (
            '--pmpnn_json_flags is used instead of --pmpnn_design_chains / --pmpnn_designable_res; ' +
            'do not combine them'
        )
    }
    if (hasDesignChains && hasDesignRes) {
        errors << '--pmpnn_design_chains and --pmpnn_designable_res are mutually exclusive'
    }

    def numSeq = (params.pmpnn_num_seq_per_target != null) ? (params.pmpnn_num_seq_per_target as int) : 1
    def batchSize = (params.pmpnn_batch_size != null) ? (params.pmpnn_batch_size as int) : 1
    if (numSeq < 1) {
        errors << "--pmpnn_num_seq_per_target must be >= 1 (got '${params.pmpnn_num_seq_per_target}')"
    }
    if (batchSize < 1) {
        errors << "--pmpnn_batch_size must be >= 1 (got '${params.pmpnn_batch_size}')"
    }
    if (numSeq >= 1 && batchSize >= 1) {
        if (batchSize > numSeq) {
            errors << (
                "--pmpnn_batch_size (${batchSize}) exceeds --pmpnn_num_seq_per_target (${numSeq}): " +
                'upstream floor-divides num_seq_per_target // batch_size and would silently emit 0 sequences'
            )
        }
        else if (numSeq % batchSize != 0) {
            def effective = numSeq.intdiv(batchSize) * batchSize
            warnings << (
                "--pmpnn_num_seq_per_target (${numSeq}) is not divisible by --pmpnn_batch_size (${batchSize}): " +
                "upstream floor division will emit ${effective} sequence(s) per temperature instead of ${numSeq}"
            )
        }
    }

    // PROTEINMPNN places --pmpnn_extra_args last, so an argparse last-flag-wins
    // override of a managed flag silently defeats the variant fan-out: the shadow
    // install only symlinks ${meta.model_name}.pt, and the publish directory and
    // design IDs are minted from the variant the workflow resolved, not from
    // whatever the overridden run actually loaded.
    def managedFlags = ['--model_name', '--pdb_dir', '--out_folder', '--design_specs_json']
    if (pmpnnParamSet(params.pmpnn_extra_args)) {
        def tokens = params.pmpnn_extra_args.toString().split(/\s+/).collect { it.trim() }.findAll { it }
        def clashes = managedFlags.findAll { flag ->
            tokens.any { tok -> tok == flag || tok.startsWith("${flag}=") }
        }
        if (clashes) {
            errors << (
                "--pmpnn_extra_args must not set ${clashes.join(', ')}: " +
                'these are managed by the PROTEINMPNN process and by the weight variant ' +
                '(use --pmpnn_model_name or --pmpnn_weights to choose weights)'
            )
        }
    }

    def binderStr = hasRefoldBinder ? params.refold_binder_chain.toString().trim() : ''
    def targetStr = pmpnnParamSet(params.refold_target_chain) ? params.refold_target_chain.toString().trim() : ''
    if (binderStr) {
        if (!(binderStr ==~ /^[A-Za-z0-9]+$/)) {
            errors << "--refold_binder_chain must be a single chain ID (got '${binderStr}')"
        }
    }
    if (targetStr) {
        if (!(targetStr ==~ /^[A-Za-z0-9]+$/)) {
            errors << "--refold_target_chain must be a single chain ID (got '${targetStr}')"
        }
    }
    if (binderStr && targetStr && binderStr == targetStr) {
        errors << "--refold_binder_chain and --refold_target_chain must be distinct (both '${binderStr}')"
    }

    return [errors, warnings]
}

String pmpnnShellQuote(String s) {
    return "'" + s.replace("'", "'\"'\"'") + "'"
}

/**
 * Build disjoint CLI argument strings for generate_json.py and run_protein_mpnn.py.
 * File-path flags (--bias_AA_dict, --bias_by_res_dict) and managed paths (--pdb_dir,
 * --out_folder, --model_name) are wired by the PROTEINMPNN process itself.
 */
Map pmpnnBuildArgs(Map params, Map _variant) {
    def jsonArgs = []
    def mpnnArgs = []

    def designChains = ''
    if (pmpnnParamSet(params.pmpnn_design_chains)) {
        designChains = params.pmpnn_design_chains.toString().trim()
    }
    else if (
        !pmpnnParamSet(params.pmpnn_designable_res)
        && !pmpnnParamSet(params.pmpnn_json_flags)
        && !pmpnnParamSet(params.pmpnn_res_specs_json)
        && pmpnnParamSet(params.refold_binder_chain)
    ) {
        designChains = params.refold_binder_chain.toString().trim()
    }

    if (!pmpnnParamSet(params.pmpnn_json_flags)) {
        def jsonScalarTable = [
            pmpnn_designable_res        : '--designable_res',
            pmpnn_default_design_setting: '--default_design_setting',
            pmpnn_symmetric_res         : '--symmetric_res',
            pmpnn_cluster_center        : '--cluster_center',
        ]
        jsonScalarTable.each { paramKey, flag ->
            def val = params[paramKey]
            if (pmpnnParamSet(val)) {
                jsonArgs << "${flag} ${pmpnnShellQuote(val.toString().trim())}"
            }
        }
        if (pmpnnParamSet(params.pmpnn_cluster_center) && params.pmpnn_cluster_radius != null) {
            jsonArgs << "--cluster_radius ${params.pmpnn_cluster_radius}"
        }
    }

    def mpnnScalarTable = [
        pmpnn_backbone_noise     : '--backbone_noise',
        pmpnn_num_seq_per_target : '--num_seq_per_target',
        pmpnn_batch_size         : '--batch_size',
        pmpnn_sampling_temp      : '--sampling_temp',
        pmpnn_global_omit_AAs    : '--global_omit_AAs',
    ]
    mpnnScalarTable.each { paramKey, flag ->
        def val = params[paramKey]
        if (val != null && val != false && val.toString().trim() != '') {
            mpnnArgs << "${flag} ${pmpnnShellQuote(val.toString().trim())}"
        }
    }

    def mpnnBoolTable = [
        pmpnn_destabilize         : '--destabilize',
        pmpnn_dump_probs          : '--dump_probs',
        pmpnn_af2_formatted_output: '--af2_formatted_output',
        pmpnn_experimental        : '--experimental',
        pmpnn_pairwise            : '--pairwise',
    ]
    mpnnBoolTable.each { paramKey, flag ->
        if (params[paramKey] == true || params[paramKey]?.toString()?.equalsIgnoreCase('true')) {
            mpnnArgs << flag
        }
    }

    if (pmpnnParamSet(params.pmpnn_extra_args)) {
        mpnnArgs << params.pmpnn_extra_args.toString().trim()
    }

    return [
        json_args    : jsonArgs.join(' '),
        mpnn_args    : mpnnArgs.join(' '),
        design_chains: designChains,
    ]
}
