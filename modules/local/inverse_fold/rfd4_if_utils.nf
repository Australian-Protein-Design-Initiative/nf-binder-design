/*
Variant resolution and parameter validation for the rfd4_proteina inverse-folding
engine (--inverse_fold_with rfd4_proteina).

RFD4-Proteina ships one inference model rather than a family of weight sets, so
unlike ProteinMPNN it contributes a single variant.

Strict-syntax safe: no classes, no @Field, no switch, no classic for/while.
*/

// The checkpoint rfd4-generate resolves by default (hf_ckpt_path), recorded in the
// scores table so a design can be traced back to the weights that made it.
def rfd4ifDefaultCheckpoint() {
    return 'nvidia/RFD4-Proteina'
}

// Compared as a string: Nextflow gives a boolean for `--flag false` but the literal
// string when the same value comes from a -params-file or a config.
boolean rfd4ifSet(def value) {
    return !(value == null || value.toString().trim().toLowerCase() in ['false', '0', ''])
}

/**
 * Hydra overrides for the inverse-folding sampler, built from the --rfd4if_* params.
 *
 * Unset (false) knobs are left out entirely so the container's own defaults apply,
 * rather than being pinned here to values that would go stale with the model.
 */
String rfd4ifHydraArgs(Map params) {
    def parts = []
    if (rfd4ifSet(params.rfd4if_recycle_strategy)) {
        parts << "recycle_strategy=${params.rfd4if_recycle_strategy}".toString()
    }
    if (rfd4ifSet(params.rfd4if_nsteps)) {
        parts << "generation.args.nsteps=${params.rfd4if_nsteps}".toString()
    }
    if (rfd4ifSet(params.rfd4if_tsr_k)) {
        parts << "generation.model.local_latents.simulation_step_params.tsr_k=${params.rfd4if_tsr_k}".toString()
    }
    if (rfd4ifSet(params.rfd4if_tsr_sigma)) {
        parts << "generation.model.local_latents.simulation_step_params.tsr_sigma=${params.rfd4if_tsr_sigma}".toString()
    }
    if (!rfd4ifSet(params.rfd4if_compile_lengths)) {
        parts << 'compile_lengths=null'
    }
    if (rfd4ifSet(params.rfd4if_extra_args)) {
        parts << params.rfd4if_extra_args.toString()
    }
    return parts.join(' ')
}

List<String> rfd4ifDesignChains(Map params) {
    if (!rfd4ifSet(params.rfd4if_design_chains)) {
        return []
    }
    return params.rfd4if_design_chains.toString().split(',').collect { it.trim() }.findAll { it }
}

List<Map> rfd4ifVariants(Map params) {
    return [
        [
            engine       : 'rfd4_proteina',
            code         : 'rfd4',
            variant      : 'default',
            checkpoint   : rfd4ifDefaultCheckpoint(),
            design_chains: rfd4ifDesignChains(params).join(','),
            omit_cys     : rfd4ifSet(params.rfd4if_omit_cys),
            n_designs    : (params.rfd4if_n_designs ?: 1) as int,
            batch_size   : (params.rfd4if_batch_size ?: 1) as int,
            seed         : (params.rfd4if_seed ?: 0) as int,
            hydra_args   : rfd4ifHydraArgs(params),
        ],
    ]
}

List rfd4ifValidate(Map params) {
    def errors = []
    def warnings = []

    def nDesigns = (params.rfd4if_n_designs ?: 1) as int
    def batchSize = (params.rfd4if_batch_size ?: 1) as int
    if (nDesigns < 1) {
        errors << "--rfd4if_n_designs must be at least 1 (got ${nDesigns})"
    }
    if (batchSize < 1) {
        errors << "--rfd4if_batch_size must be at least 1 (got ${batchSize})"
    }
    if (batchSize > nDesigns) {
        errors << (
            "--rfd4if_batch_size (${batchSize}) must be <= --rfd4if_n_designs (${nDesigns}); " +
            'rfd4-generate would otherwise produce fewer designs than requested'
        )
    }

    def chains = rfd4ifDesignChains(params)
    def badChains = chains.findAll { !(it ==~ /^[A-Za-z][A-Za-z0-9_]*$/) }
    if (badChains) {
        errors << (
            "--rfd4if_design_chains contains invalid chain id(s) ${badChains.join(', ')}; " +
            "expected comma-separated chain ids such as 'B' or 'A,B'"
        )
    }
    if (chains.size() != chains.unique().size()) {
        errors << "--rfd4if_design_chains lists a chain more than once ('${params.rfd4if_design_chains}')"
    }

    if (chains) {
        // The upstream docs describe generation=inverse_folding as holding the whole input
        // fixed and resampling all of its sequence, and do not say whether the C_SEQ
        // condition that pins the other chains is honoured in that mode. The adapter fails
        // the task if a pinned chain comes back changed, so this cannot pass silently.
        warnings << (
            "--rfd4if_design_chains '${chains.join(',')}' redesigns part of the structure. " +
            'RFD4-Proteina is told to keep the other chains with a C_SEQ condition, which is ' +
            'a model condition rather than a hard constraint; a design that changes a pinned ' +
            'chain fails the run rather than being scored.'
        )
    }

    return [errors, warnings]
}
