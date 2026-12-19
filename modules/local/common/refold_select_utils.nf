/*
Choosing which designs go through to refold scoring.

Refolding is the expensive, held-out second opinion: every design has already been
cofolded once by the pipeline's own predictor (AF2 initial guess in rfd, RF3 in rfd3,
BindCraft's and Germinal's own AF2 passes), and refolding asks a different set of
predictors the same question about a subset worth the GPU time. So what gets filtered
on is the primary cofold's scores, which is why selection takes a score map per design
and reads nothing out of the structure itself.

Three controls, and they compose:

  --refold_filter 'ipsae>=0.5;pae_interaction<=10'   a threshold gate: every design
                                                     that passes goes through
  --refold_sort_by '-ipsae'                          rank by one metric
  --refold_max 20                                    cap how many go through

The gate is per-design, so it costs nothing to wait for: a design is admitted as soon
as its own scores exist, and refolding starts while the rest are still being scored.
Ranking is not. "The best 20" is not knowable until the last design is in, so
--refold_sort_by makes the refold wait for the whole set. That trade-off is why they
are separate parameters rather than one.

--refold_max without --refold_sort_by keeps streaming and takes the first N to arrive.
That is arbitrary with respect to quality, but it is what a user who wants "some of
them, cheaply" is asking for, and it is what rfd4_proteina did before this existed.

These are plain functions in a module so that nf-test can drive them directly
(see tests/modules/local/common/refold_select_utils.nf.test).
*/

// Operators, matching bin/filter_designs.py so one filter syntax covers both. Longest
// first: matched the other way round, '>' would claim the '>' of '>=' and leave '='.
include { foldValidationParseMethods } from '../fold/common/fold_validation'
include { foldParams } from '../fold/common/fold_params'

def refoldFilterOperators() {
    return ['>=', '<=', '==', '!=', '>', '<', '=']
}

/*
Split a filter spec into [metric, op, value] maps.

Semicolon-separated, as everywhere else filters are written in this pipeline
(--rfd_filters, --rfd3_filters). An empty or falsy spec is no filters at all, not a
filter that rejects everything.
*/
def parseRefoldFilters(spec) {
    if (!spec || spec.toString().trim().isEmpty()) {
        return []
    }
    def expression = ~/^\s*([A-Za-z0-9_.]+)\s*(>=|<=|==|!=|>|<|=)\s*(.+?)\s*$/
    return spec.toString().split(';')
        .collect { it.trim() }
        .findAll { !it.isEmpty() }
        .collect { text ->
            def match = expression.matcher(text)
            if (!match.matches()) {
                throw new IllegalArgumentException(
                    "Cannot parse filter expression '${text}'. Expected <metric><operator><value>, " +
                    "with the operator one of ${refoldFilterOperators().join(', ')} - for example 'ipsae>=0.5'."
                )
            }
            return [metric: match.group(1), op: match.group(2), value: match.group(3)]
        }
}

/*
A score value as a Double, or null where it is not a number.

Score tables write missing values in several ways depending on which tool produced
them - an empty cell, the string 'None' from a pandas round trip, 'NA', 'nan' - and
all of them mean the same thing here.
*/
def refoldNumeric(value) {
    if (value == null) {
        return null
    }
    if (value instanceof Number) {
        def d = (value as Number).doubleValue()
        return Double.isNaN(d) ? null : d
    }
    def text = value.toString().trim()
    if (text.isEmpty() || text.toLowerCase() in ['none', 'na', 'nan', 'null']) {
        return null
    }
    try {
        def d = Double.parseDouble(text)
        return Double.isNaN(d) ? null : d
    }
    catch (NumberFormatException ignored) {
        return null
    }
}

// Compare one score against one parsed filter, coercing as bin/filter_designs.py does.
def refoldCompare(score, String op, String expected) {
    def wanted = refoldNumeric(expected)
    if (wanted != null) {
        def actual = refoldNumeric(score)
        // A design whose metric is missing fails every numeric comparison, '!=' included:
        // letting it pass != would admit exactly the designs nothing is known about.
        if (actual == null) {
            return false
        }
        if (op == '>') return actual > wanted
        if (op == '<') return actual < wanted
        if (op == '>=') return actual >= wanted
        if (op == '<=') return actual <= wanted
        if (op == '==' || op == '=') return actual == wanted
        if (op == '!=') return actual != wanted
    }

    def lowered = expected.toLowerCase()
    if (lowered in ['true', 'yes', 'false', 'no']) {
        def wantedBool = lowered in ['true', 'yes']
        def actualBool = score == null
            ? false
            : (score instanceof Boolean ? score : score.toString().toLowerCase() in ['true', 'yes', '1'])
        if (op == '==' || op == '=') return actualBool == wantedBool
        if (op == '!=') return actualBool != wantedBool
        throw new IllegalArgumentException(
            "Operator '${op}' does not apply to the boolean value '${expected}'."
        )
    }

    def actual = score == null ? '' : score.toString()
    if (op == '==' || op == '=') return actual == expected
    if (op == '!=') return actual != expected
    if (op == '>') return actual > expected
    if (op == '<') return actual < expected
    if (op == '>=') return actual >= expected
    if (op == '<=') return actual <= expected
    return false
}

/*
Whether a design's scores satisfy every filter.

A metric the score table does not have is a mistake in the filter rather than a design
that fails it, so it stops the run and names what is available. Silently rejecting
everything would look like a threshold that is merely too tight, and the run would
report "0 designs refolded" with nothing to say why.
*/
def refoldPasses(Map scores, List filters, String design_id = null) {
    return filters.every { f ->
        if (!scores.containsKey(f.metric)) {
            throw new IllegalArgumentException(
                "Filter metric '${f.metric}' is not a column in the scores" +
                (design_id ? " for design '${design_id}'" : '') + '. Available: ' +
                (scores.keySet().sort().join(', ') ?: '(no scores at all)')
            )
        }
        return refoldCompare(scores[f.metric], f.op, f.value)
    }
}

/*
Split a sort spec into its metric and direction.

A leading '-' means descending, as in --refold_sort_by '-ipsae' for "highest ipSAE
first". Metrics where low is good - pae_interaction, rmsd - need no prefix.
*/
def parseRefoldSortKey(spec) {
    if (!spec || spec.toString().trim().isEmpty()) {
        return null
    }
    def text = spec.toString().trim()
    def descending = text.startsWith('-')
    def key = descending ? text.substring(1).trim() : text
    if (key.isEmpty()) {
        throw new IllegalArgumentException("--refold_sort_by '${spec}' names no metric.")
    }
    return [key: key, descending: descending]
}

/*
Order two designs by a sort key.

Designs with no value for the metric go last whichever direction is asked for: an
unscored design is not a good one, and sorting it to the front would have --refold_max
select precisely the designs nothing is known about.
*/
def compareRefoldScores(Map a, Map b, Map sort) {
    def valA = refoldNumeric(a?.get(sort.key))
    def valB = refoldNumeric(b?.get(sort.key))
    if (valA == null && valB == null) {
        return 0
    }
    if (valA == null) {
        return 1
    }
    if (valB == null) {
        return -1
    }
    return sort.descending ? (valB <=> valA) : (valA <=> valB)
}

/*
Apply ranking and the cap to designs already through the gate.

Entries are [meta, structure, scores] triples; the return keeps that shape and that
order, so the caller can report on what came back.
*/
def rankRefoldDesigns(List entries, Map sort, Integer max) {
    def ordered = sort
        ? entries.toSorted { a, b -> compareRefoldScores((a[2] ?: [:]) as Map, (b[2] ?: [:]) as Map, sort) }
        : entries
    return (max != null && max > 0) ? ordered.take(max) : ordered
}

/*
Drop the trailing _model<N> that a predictor adds to a structure filename.

BindCraft writes an accepted design to <design>_model<N>.pdb, where N is which of its
five AF2 models produced the structure, while final_design_stats.csv names the same
design in its Design column without that suffix. Joining the structures to their
scores on the raw filename therefore matches nothing: every design arrives at the
refold with an empty score map, so --refold_filter admits all of them and
--refold_sort_by ranks none of them, with no error anywhere to say so.

The design id itself keeps the suffix - two models of one design are two structures and
have to stay distinguishable - so this is only for the join key.
*/
def refoldStripModelSuffix(name) {
    return name?.toString()?.replaceFirst(/_model\d+$/, '')
}

/*
Metric names a run could have sorted by, for the message when --refold_sort_by names
one that is not there.

Only columns with a numeric value somewhere in the set are offered: a design's scores
map also carries its sequence, its notes and its id, and suggesting those as sort keys
would send the reader down a second wrong turn. The list is capped because a refold
score table runs to sixty-odd columns and a warning nobody reads to the end helps
nobody.
*/
def refoldSortKeySuggestions(List entries, int limit = 12) {
    def numeric = [] as Set
    entries.each { entry ->
        ((entry[2] ?: [:]) as Map).each { key, value ->
            if (refoldNumeric(value) != null) {
                numeric << key.toString()
            }
        }
    }
    if (!numeric) {
        return 'No design carries any numeric score, so nothing here can be ranked.'
    }
    def names = numeric.toList().sort()
    def shown = names.take(limit)
    def tail = names.size() > limit ? ", and ${names.size() - limit} more" : ''
    return "Metrics available: ${shown.join(', ')}${tail}."
}

// --refold_max as a positive Integer, or null for "no cap".
def refoldMaxValue(max) {
    if (max == null || max == false) {
        return null
    }
    def value = max instanceof Number
        ? (max as Number).intValue()
        : Integer.parseInt(max.toString().trim())
    return value > 0 ? value : null
}

/*
Whether the whole design set has to be in hand before refolding can start.

The cap is what forces it, with or without a rank: "the best N" needs the last design
scored, and "the first N" needs a count shared across the channel. A threshold gate
admits designs one at a time, so refolding overlaps the scoring of the designs still
to come, and a rank with no cap changes only the order of a set that goes through
whole - which is why that case keeps streaming rather than collecting for nothing.
*/
def refoldNeedsCompleteSet(sort_by, max) {
    return refoldMaxValue(max) != null
}

// The selection report's header, matching refoldReportRow.
def refoldReportHeader() {
    return ['design_id', 'refold_selection', 'refold_rank', 'refold_sort_metric', 'refold_sort_value'].join('\t')
}

/*
The --refold_* section of a workflow's --help, so that six workflows describe the same
parameters the same way.

Indented to sit inside a .stripIndent() help string at the usual eight spaces; a
caller splices it in with ${refoldHelpText(params)}.
*/
def refoldHelpText(Map params) {
    return """Refold scoring (--refold_with):
            A held-out second opinion on the designs this run has already cofolded with
            its own predictor. Folds each design's binder sequence against its target
            with the engines you name, compares the result with the design, and scores
            the rebuilt interface. Every engine gives the same columns in
            combined_scores.tsv, prefixed with the engine name: confidence (iptm,
            ipSAE, plddt, ptm), RMSD against the design (target-aligned binder and
            whole complex), the binder folded on its own, and BindCraft interface
            metrics. A cross-engine consensus_z ranks designs when more than one engine
            is named.

            --refold_with          Comma-separated engines: af2, af2_mono, boltz, rf3,
                                   protenix, af3, openfold3, chai1, esmfold2,
                                   esmfold2_fast [default: ${params.refold_with}]

            Which designs are refolded, from the first cofold's scores. Both are
            optional, and refold_selection.tsv records what happened to every design:
            --refold_filter        Threshold gate, semicolon-separated, same syntax as
                                   --rfd_filters, eg 'ipsae>=0.5;pae_interaction<=10'.
                                   Per-design, so refolding starts while the rest of the
                                   set is still being scored [default: ${params.refold_filter}]
            --refold_sort_by       Rank by one metric before --refold_max takes the best
                                   of them; '-' prefix for descending. Write it with an
                                   '=', as --refold_sort_by='-ipsae', or Nextflow reads
                                   the leading '-' as one of its own options. Cannot
                                   stream: the refold waits for every design to be
                                   scored [default: ${params.refold_sort_by}]
            --refold_max           Cap on designs refolded. With --refold_sort_by, the
                                   best N; without it, the first N to be scored
                                   [default: ${params.refold_max}]

            --refold_metrics       Summary columns carried into combined_scores.tsv
                                   [default: ${params.refold_metrics}]
            --refold_structure_stat  How several samples per design reduce to one RMSD
                                   and one interface score: selected|min|first|mean|max
                                   [default: ${params.refold_structure_stat}, both read
                                   from the best-ranked sample]
            --refold_binder_monomer  Also fold each binder alone, for the monomer-vs-complex
                                   and monomer-vs-design comparisons [default: ${params.refold_binder_monomer}]
            --refold_monomer_single_sequence  Fold that monomer from sequence alone, with no
                                   MSA search [default: ${params.refold_monomer_single_sequence}]
            --refold_interface_scoring  BindCraft interface metrics on the refolded complex
                                   [default: ${params.refold_interface_scoring}]
            --refold_output_rmsd_aligned  Keep the superimposed structures from the RMSD
                                   comparisons [default: ${foldParams(params, 'output_rmsd_aligned')}]

            In a design workflow the fold stack only ever runs for the refold, so
            every flag on it carries the refold_ prefix and the unprefixed spelling
            is not read. Setting an unprefixed one fails the run with the name to
            use. What stays unprefixed, and why, is under SITE CONFIGURATION and
            STRUCTURAL NOVELTY below. See docs/docs/subworkflows/refold.md.

            --refold_n_predictions  Structures per design per engine, as that many
                                   independent seeds of one sample each. Engines that
                                   take a seed list (esmfold2, openfold3, protenix) run
                                   them in one job rather than one per seed. AF2 is the
                                   exception: it emits its 5 trained models per run, so
                                   --refold_af2_keep_models decides how many runs
                                   [default: ${foldParams(params, 'n_predictions')}]
            --refold_msa_method    jackhmmer_af2|mmseqs2_colabfold [default: ${foldParams(params, 'msa_method')}]
            --refold_create_target_msa  Build an MSA for the target [default: ${foldParams(params, 'create_target_msa')}]
            --refold_create_binder_msa  Build an MSA for the binder [default: ${foldParams(params, 'create_binder_msa')}]
            --refold_target_msa    An A3M for the target, built elsewhere, used instead of
                                   searching for one. Its first record must be the target
                                   sequence. Not with --refold_create_target_msa.
                                   [default: ${foldParams(params, 'target_msa')}]
            --refold_use_msa_server  Let the engine fetch its own MSA [default: ${foldParams(params, 'use_msa_server')}]
            --refold_use_remote_server  Query the ColabFold API rather than searching
                                   locally [default: ${foldParams(params, 'use_remote_server')}]
            --refold_msa_subsample  MSA depth sweep for the refold [default: ${foldParams(params, 'msa_subsample')}]
            --refold_consensus_metric / --refold_z_stat / --refold_z_scope / --refold_min_pool
                                   Ranking, as in --method fold_pulldown
            --refold_fold_seed_list  Give engines that take a seed list every seed in one
                                   job, instead of one job per seed [default: ${foldParams(params, 'fold_seed_list')}]

            Templates for the refold:
            --refold_templates     Template structures, matched to the folded chains by
                                   sequence [default: ${foldParams(params, 'templates')}]
            --refold_binder_templates  Match templates to the binder chain too
                                   [default: ${foldParams(params, 'binder_templates')}]
            --refold_template_min_identity / --refold_template_min_coverage
                                   Match cutoffs [default: ${foldParams(params, 'template_min_identity')} / ${foldParams(params, 'template_min_coverage')}]
            --refold_template_min_aligned / --refold_template_max_per_chain
                                   [default: ${foldParams(params, 'template_min_aligned')} / ${foldParams(params, 'template_max_per_chain')}]
            --refold_boltz_template_force / --refold_boltz_template_threshold
                                   Hold Boltz's templated chains near their template,
                                   within N Angstrom [default: ${foldParams(params, 'boltz_template_force')} / ${foldParams(params, 'boltz_template_threshold')}]

            Every engine flag from --method fold --help applies here too, under its
            refold_ name:
            AF2        --refold_af2_keep_models, --refold_af2_model_preset,
                       --refold_af2_no_relax, --refold_af2_random_seed, and 6 more
            AF3        --refold_af3_batch_size, --refold_af3_seeds,
                       --refold_af3_num_recycles, --refold_af3_paired_msa,
                       --refold_af3_templates, --refold_af3_run_data_pipeline
            Boltz      --refold_boltz_batch_size, --refold_boltz_seed,
                       --refold_boltz_recycling, --refold_boltz_sampling_steps
            Chai-1     --refold_chai1_batch_size, --refold_chai1_seeds,
                       --refold_chai1_num_trunk_recycles,
                       --refold_chai1_num_diffn_timesteps
            ESMFold2   --refold_esmfold2_batch_size, --refold_esmfold2_seeds,
                       --refold_esmfold2_single_sequence,
                       --refold_esmfold2_msa_max_depth, --refold_esmfold2_num_loops,
                       --refold_esmfold2_num_sampling_steps
            OpenFold3  --refold_openfold3_batch_size, --refold_openfold3_seeds
            Protenix   --refold_protenix_batch_size, --refold_protenix_seeds, and 5 more
            RF3        --refold_rf3_batch_size, --refold_rf3_seed,
                       --refold_rf3_num_steps, --refold_rf3_n_recycles,
                       --refold_rf3_ckpt_path,
                       --refold_rf3_early_stopping_plddt_threshold

            --refold_target_fasta  Refold against this target instead of the one in the
                                   designs: one FASTA record per target polymer chain, in
                                   --refold_target_chain order. This is how a design made
                                   against a truncated construct is refolded against the
                                   full-length protein; pair it with --refold_templates
                                   and --refold_target_msa for that target's structure and
                                   MSA [default: ${params.refold_target_fasta}]
            --refold_target_structure
                                   Replace the entire target assembly (sequences, PTMs,
                                   ligands, nucleic acids and bonds) with this target-only
                                   mmCIF; also included automatically in --refold_templates
                                   (mutually exclusive with --refold_target_fasta and
                                   --refold_bonds_from) [default: ${params.refold_target_structure}]
            --refold_target_id     Name given to the target assembly [default: ${params.refold_target_id}]
            --refold_bonds_from    Structure whose _struct_conn bond topology is inherited
                                   into the refold folding spec (defaults to the workflow's
                                   input structure) [default: ${foldParams(params, 'bonds_from')}]
            --refold_drop_unsupported_entities
                                   Allow refolding with engines that cannot represent
                                   non-protein entities or covalent bonds in the target
                                   [default: ${foldParams(params, 'drop_unsupported_entities')}]
            --refold_dockq         Compute DockQ, fnat, iRMSD, LRMSD, interface lDDT and
                                   clash counts [default: ${params.refold_dockq}]

            Renamed, still accepted with a warning: --refold_oracles and
            --refold_oracles_max are --refold_with and --refold_max;
            --refold_af2ig_filters is --refold_filter. Renamed and now an error:
            --refold_oracle_metrics is --refold_metrics, --refold_oracle_target_id is
            --refold_target_id, and --boltz_refold_batch_size is
            --refold_boltz_batch_size (samples per fold job, not designs per task).
            Still an error, because they are spelled differently from the flags
            that replaced them: --refold_target_templates is --refold_templates and
            --refold_alignment is --refold_target_msa."""
}

/*
Which column of a score table names the design.

Workflows that hand REFOLD a table written by the design tool rather than by this
pipeline - BindCraft's final_design_stats.csv, Germinal's accepted_designs.csv - do not
all spell the identifier the same way, and the spelling can change with the tool. The
candidates are tried in order and the first one the table has wins.

Failing here, naming the columns that are actually present, beats returning null: the
join that follows would drop every design, and the run would report nothing refolded
with no indication that the key was the problem.
*/
def refoldIdColumn(Map row, List candidates, String workflow_name) {
    def found = candidates.find { row.containsKey(it) }
    if (!found) {
        throw new IllegalArgumentException(
            "${workflow_name}: cannot tell which column of the score table names each design. " +
            "Looked for ${candidates.join(', ')}; the table has ${row.keySet().sort().join(', ')}. " +
            'Refolding needs it to match each score row to its structure.'
        )
    }
    return found
}

/*
Stop a run that uses a parameter name refolding no longer has.

Refolding used to be several paths with a parameter set each - --refold_oracles beside
--full_refold_with, --refold_af2ig_filters in rfd only, MSA and template options of its
own - and they are now one path with one set of names. Every old name is still declared
(conf/refold.config) so that setting one fails here with its replacement named, rather
than drawing Nextflow's generic unknown-parameter warning, which is easy to lose in a
long log while the run carries on with the default.

The unprefixed fold-stack flags are caught the same way, and need no declaration to be:
a design workflow does not declare them at all (conf/refold_fold_stack.config), so the
key is in params only if the run set it, and setting it would otherwise do nothing at
all. The refold's own flag is the same name with refold_ in front.
*/
def refoldRenamedFoldStackParams() {
    return [
        'bonds_from', 'drop_unsupported_entities',
        'n_predictions', 'msa_method', 'create_target_msa', 'create_binder_msa',
        'target_msa', 'use_msa_server', 'templates', 'msa_subsample',
        'msa_subsample_include_full',
        'consensus_metric', 'z_stat', 'z_scope', 'min_pool', 'output_rmsd_aligned',
        'boltz_batch_size', 'boltz_seed', 'boltz_recycling', 'boltz_sampling_steps',
        'af2_model_preset', 'af2_db_preset', 'af2_max_template_date', 'af2_random_seed',
        'af2_num_predictions_per_model', 'af2_keep_models', 'af2_no_relax',
        'af2_publish_pkl', 'af2_monomer_model_preset', 'af2_chain_break_offset',
        'protenix_seeds', 'protenix_cycle', 'protenix_step', 'protenix_batch_size',
        'protenix_model_name', 'protenix_use_msa', 'protenix_need_atom_confidence',
        'binder_templates', 'template_min_identity', 'template_min_coverage',
        'template_min_aligned', 'template_max_per_chain',
        'boltz_template_force', 'boltz_template_threshold',
        'use_remote_server', 'fold_seed_list',
        'af3_batch_size', 'af3_seeds', 'af3_num_recycles', 'af3_paired_msa', 'af3_templates',
        'af3_run_data_pipeline',
        'openfold3_batch_size', 'openfold3_seeds',
        'chai1_batch_size', 'chai1_seeds',
        'chai1_num_trunk_recycles', 'chai1_num_diffn_timesteps',
        'esmfold2_batch_size', 'esmfold2_seeds',
        'esmfold2_num_loops', 'esmfold2_num_sampling_steps', 'esmfold2_msa_max_depth',
        'esmfold2_single_sequence',
        'rf3_seed',
    ]
}

def checkRefoldParamRenames(Map params, String workflow_name) {
    def unprefixed = refoldRenamedFoldStackParams().findAll { params.containsKey(it) }
    if (unprefixed) {
        throw new IllegalArgumentException(
            "${workflow_name}: ${unprefixed.collect { "--${it}" }.join(', ')} " +
            "${unprefixed.size() == 1 ? 'is' : 'are'} not read by a design workflow. " +
            'The fold stack here only ever runs for the refold, so its flags carry the ' +
            "refold_ prefix: use ${unprefixed.collect { "--refold_${it}" }.join(', ')}."
        )
    }

    [
        refold_target_templates: '--refold_templates',
        refold_alignment: '--refold_target_msa',
    ].each { name, replacement ->
        if (params[name]) {
            throw new IllegalArgumentException(
                "${workflow_name}: --${name} has been replaced; use ${replacement}."
            )
        }
    }

    [
        refold_oracle_metrics: '--refold_metrics',
        refold_oracle_target_id: '--refold_target_id',
    ].each { name, replacement ->
        if (params[name]) {
            throw new IllegalArgumentException(
                "${workflow_name}: --${name} has been renamed; use ${replacement}."
            )
        }
    }

    if (params.boltz_refold_batch_size) {
        throw new IllegalArgumentException(
            "${workflow_name}: --boltz_refold_batch_size is gone. It batched several designs " +
            'into one Boltz refold comparison task, and the refold is not Boltz-specific any ' +
            'more; use --refold_boltz_batch_size, which is samples per fold job.'
        )
    }
}

def refoldTokeniseCifLine(String line) {
    def tokens = []
    def n = line.length()
    def idx = [0]
    line.eachWithIndex { ch, i ->
        if (i < idx[0]) {
            return
        }
        if (ch == ' ' || ch == '\t') {
            return
        }
        if (ch == '#') {
            idx[0] = n
            return
        }
        if (ch == '\'' || ch == '"') {
            def end = line.indexOf(ch, i + 1)
            if (end > i) {
                tokens << line.substring(i + 1, end)
                idx[0] = end + 1
            }
            else {
                tokens << line.substring(i + 1)
                idx[0] = n
            }
            return
        }
        def sp = line.indexOf(' ', i)
        def tb = line.indexOf('\t', i)
        def end = n
        if (sp >= 0 && sp < end) {
            end = sp
        }
        if (tb >= 0 && tb < end) {
            end = tb
        }
        tokens << line.substring(i, end)
        idx[0] = end
    }
    return tokens
}

def refoldInspectStructureFeatures(def target_file) {
    def features = [
        has_non_polymer: false,
        has_branched: false,
        has_nucleic_acid: false,
        has_ptm: false,
        has_covale_bond: false,
        has_intra_protein_bond: false,
        has_nucleic_bond: false,
    ]
    def name_lc = target_file.name.toLowerCase()
    def is_gz = name_lc.endsWith('.gz')
    def base_lc = is_gz ? name_lc.substring(0, name_lc.length() - 3) : name_lc
    def is_cif = base_lc.endsWith('.cif') || base_lc.endsWith('.mmcif')
    def is_pdb = base_lc.endsWith('.pdb') || base_lc.endsWith('.ent')
    if (!is_cif && !is_pdb) {
        return features
    }

    def water_names = ['HOH', 'WAT', 'DOD'] as Set
    def std_aa = [
        'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
        'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL', 'UNK',
    ] as Set
    def nuc_res = ['DA', 'DT', 'DG', 'DC', 'DU', 'DI', 'A', 'U', 'G', 'C', 'I'] as Set

    def raw_stream = new java.io.FileInputStream(target_file)
    def in_stream = is_gz ? new java.util.zip.GZIPInputStream(raw_stream) : raw_stream
    def reader = new java.io.BufferedReader(new java.io.InputStreamReader(in_stream, 'UTF-8'))

    if (is_pdb) {
        reader.withCloseable { br ->
            br.eachLine { line ->
                if (line.startsWith('HETATM') && line.length() >= 20) {
                    def rn = line.substring(17, 20).trim().toUpperCase()
                    if (!(rn in water_names)) {
                        features.has_non_polymer = true
                    }
                }
                else if (line.startsWith('ATOM') && line.length() >= 20) {
                    def rn = line.substring(17, 20).trim().toUpperCase()
                    if (rn in nuc_res) {
                        features.has_nucleic_acid = true
                    }
                }
                else if (line.startsWith('MODRES')) {
                    features.has_ptm = true
                }
                else if (line.startsWith('SSBOND')) {
                    features.has_covale_bond = true
                    if (line.length() >= 30) {
                        def c1 = line.substring(15, 16).trim()
                        def c2 = line.substring(29, 30).trim()
                        if (c1 == c2) {
                            features.has_intra_protein_bond = true
                        }
                    }
                }
                else if (line.startsWith('LINK')) {
                    features.has_covale_bond = true
                }
            }
        }
        return features
    }

    // Stream mmCIF tables (handles both single-row key-value tags and loop_ blocks).
    def state = [
        in_loop: false,
        reading_tags: false,
        tags: [],
        row_buf: [],
        poly_ent_ids: [] as Set,
        prot_chains: [] as Set,
        nuc_chains: [] as Set,
        conn_rows: [],
        kv: [:],
        seq_rows: [],
    ]
    def flush_row = { List vals ->
        def tags = state.tags as List
        if (!tags || vals.size() < tags.size()) {
            return
        }
        def map = [:]
        tags.eachWithIndex { tag, i -> map[tag] = vals[i] }
        def first = tags[0].toString()
        if (first.startsWith('_entity.')) {
            def et = (map['_entity.type'] ?: '').toString().toLowerCase()
            if (et == 'non-polymer') {
                features.has_non_polymer = true
            }
            else if (et == 'branched') {
                features.has_branched = true
            }
        }
        else if (first.startsWith('_entity_poly.')) {
            def pt = (map['_entity_poly.type'] ?: '').toString().toLowerCase()
            def eid = (map['_entity_poly.entity_id'] ?: '').toString()
            def strands = (map['_entity_poly.pdbx_strand_id'] ?: '').toString()
                .split(',')
                .collect { it.trim() }
                .findAll { it && it != '?' && it != '.' }
            if (pt.startsWith('polypeptide')) {
                if (eid) {
                    state.poly_ent_ids.add(eid)
                }
                state.prot_chains.addAll(strands)
            }
            else if (pt.contains('ribonucleotide')) {
                features.has_nucleic_acid = true
                state.nuc_chains.addAll(strands)
            }
        }
        else if (first.startsWith('_entity_poly_seq.')) {
            def eid = (map['_entity_poly_seq.entity_id'] ?: '').toString()
            def mon = (map['_entity_poly_seq.mon_id'] ?: '').toString().toUpperCase()
            if (eid && mon) {
                state.seq_rows << [eid, mon]
            }
        }
        else if (first.startsWith('_pdbx_struct_mod_residue.')) {
            features.has_ptm = true
        }
        else if (first.startsWith('_struct_conn.')) {
            def ct = (map['_struct_conn.conn_type_id'] ?: '').toString().toLowerCase()
            if (ct == 'covale') {
                features.has_covale_bond = true
                def a1 = (map['_struct_conn.ptnr1_auth_asym_id'] ?: map['_struct_conn.ptnr1_label_asym_id'] ?: '').toString()
                def a2 = (map['_struct_conn.ptnr2_auth_asym_id'] ?: map['_struct_conn.ptnr2_label_asym_id'] ?: '').toString()
                state.conn_rows << [a1, a2]
            }
        }
    }

    reader.withCloseable { br ->
        br.eachLine { raw ->
            def line = raw.trim()
            if (!line || line.startsWith('#')) {
                if (state.in_loop && !state.reading_tags) {
                    state.in_loop = false
                    state.tags = []
                    state.row_buf = []
                }
                return
            }
            if (line == 'loop_') {
                state.in_loop = true
                state.reading_tags = true
                state.tags = []
                state.row_buf = []
                return
            }
            if (line.startsWith('data_') || line.startsWith('save_')) {
                state.in_loop = false
                state.reading_tags = false
                state.tags = []
                state.row_buf = []
                return
            }
            if (line.startsWith('_')) {
                def toks = refoldTokeniseCifLine(line)
                if (state.in_loop && state.reading_tags) {
                    state.tags << toks[0]
                    return
                }
                state.in_loop = false
                state.reading_tags = false
                state.tags = []
                state.row_buf = []
                if (toks.size() >= 2) {
                    def k = toks[0]
                    def v = toks[1]
                    state.kv[k] = v
                    if (k == '_entity.type') {
                        def vl = v.toLowerCase()
                        if (vl == 'non-polymer') {
                            features.has_non_polymer = true
                        }
                        else if (vl == 'branched') {
                            features.has_branched = true
                        }
                    }
                    else if (k == '_pdbx_struct_mod_residue.id') {
                        features.has_ptm = true
                    }
                    else if (k == '_struct_conn.conn_type_id' && v.toLowerCase() == 'covale') {
                        features.has_covale_bond = true
                    }
                }
                return
            }
            if (state.in_loop) {
                state.reading_tags = false
                def toks = refoldTokeniseCifLine(line)
                if (toks) {
                    state.row_buf.addAll(toks)
                    def n_tags = (state.tags as List).size()
                    if (n_tags > 0 && state.row_buf.size() >= n_tags) {
                        flush_row.call(state.row_buf.take(n_tags))
                        state.row_buf = state.row_buf.drop(n_tags)
                    }
                }
            }
        }
    }

    // Reconcile single-row _entity_poly / _struct_conn values if non-looped.
    if (state.kv.containsKey('_entity_poly.type')) {
        def pt = state.kv['_entity_poly.type'].toString().toLowerCase()
        def eid = (state.kv['_entity_poly.entity_id'] ?: '').toString()
        def strands = (state.kv['_entity_poly.pdbx_strand_id'] ?: '').toString()
            .split(',')
            .collect { it.trim() }
            .findAll { it && it != '?' && it != '.' }
        if (pt.startsWith('polypeptide')) {
            if (eid) {
                state.poly_ent_ids.add(eid)
            }
            state.prot_chains.addAll(strands)
        }
        else if (pt.contains('ribonucleotide')) {
            features.has_nucleic_acid = true
            state.nuc_chains.addAll(strands)
        }
    }
    if ((state.kv['_struct_conn.conn_type_id'] ?: '').toString().toLowerCase() == 'covale') {
        def a1 = (state.kv['_struct_conn.ptnr1_auth_asym_id'] ?: state.kv['_struct_conn.ptnr1_label_asym_id'] ?: '').toString()
        def a2 = (state.kv['_struct_conn.ptnr2_auth_asym_id'] ?: state.kv['_struct_conn.ptnr2_label_asym_id'] ?: '').toString()
        state.conn_rows << [a1, a2]
    }

    state.seq_rows.each { pair ->
        if ((pair[0] in state.poly_ent_ids) && !(pair[1] in std_aa)) {
            features.has_ptm = true
        }
    }
    state.conn_rows.each { pair ->
        def a1 = pair[0]
        def a2 = pair[1]
        if (a1 && a1 == a2 && (a1 in state.prot_chains)) {
            features.has_intra_protein_bond = true
        }
        if ((a1 in state.nuc_chains) || (a2 in state.nuc_chains)) {
            features.has_nucleic_bond = true
        }
    }
    return features
}

def refoldPreflightCheck(Map params, List engines, String workflow_name) {
    if (!engines) {
        return
    }
    def target_struct_raw = params.containsKey('refold_target_structure') ? params.refold_target_structure : false
    if (target_struct_raw) {
        def ts_str = target_struct_raw.toString()
        def ts_lc = ts_str.toLowerCase()
        if (ts_str.contains('*') || ts_str.contains('?')) {
            throw new IllegalArgumentException(
                "${workflow_name}: --refold_target_structure must point to a single mmCIF file, got: ${ts_str}"
            )
        }
        def ts_file = new java.io.File(ts_str)
        if (ts_file.isDirectory()) {
            throw new IllegalArgumentException(
                "${workflow_name}: --refold_target_structure must point to a single mmCIF file, got directory: ${ts_str}"
            )
        }
        if (!(ts_lc ==~ /.*\.(cif|mmcif)(\.gz)?$/)) {
            throw new IllegalArgumentException(
                "${workflow_name}: --refold_target_structure requires an mmCIF file (PDB and BinaryCIF are not supported), got: ${ts_str}"
            )
        }
        if (params.containsKey('refold_target_fasta') && params.refold_target_fasta) {
            throw new IllegalArgumentException(
                "${workflow_name}: --refold_target_structure and --refold_target_fasta are mutually exclusive"
            )
        }
        if (params.containsKey('refold_bonds_from') && params.refold_bonds_from) {
            throw new IllegalArgumentException(
                "${workflow_name}: --refold_target_structure and --refold_bonds_from are mutually exclusive"
            )
        }
    }

    if (foldParams(params, 'drop_unsupported_entities')) {
        return
    }

    def raw_target = target_struct_raw ?: (params.containsKey('input_pdb') ? params.input_pdb : false)
    if (!raw_target) {
        return
    }
    def raw_str = raw_target.toString()
    if (raw_str.contains('*') || raw_str.contains('?')) {
        return
    }
    def target_file = new java.io.File(raw_str)
    if (!target_file.exists() || target_file.isDirectory()) {
        return
    }

    def feat = refoldInspectStructureFeatures(target_file)
    def conflicts = []
    engines.each { eng ->
        def reasons = []
        if (eng in ['af2', 'af2_mono']) {
            if (feat.has_non_polymer) {
                reasons << 'non-polymer ligands/ions'
            }
            if (feat.has_branched) {
                reasons << 'glycans'
            }
            if (feat.has_nucleic_acid) {
                reasons << 'DNA/RNA'
            }
            if (feat.has_ptm) {
                reasons << 'PTMs'
            }
            if (feat.has_covale_bond) {
                reasons << 'covalent bonds'
            }
        }
        else if (eng == 'openfold3') {
            if (feat.has_branched) {
                reasons << 'multi-CCD glycans'
            }
            if (feat.has_covale_bond) {
                reasons << 'covalent bonds'
            }
        }
        else if (eng == 'chai1') {
            if (feat.has_intra_protein_bond) {
                reasons << 'intra-protein covalent bonds'
            }
            if (feat.has_nucleic_bond) {
                reasons << 'nucleic-acid covalent bonds'
            }
        }
        if (reasons) {
            conflicts << "${eng} (${reasons.join(', ')})"
        }
    }
    if (conflicts) {
        throw new IllegalArgumentException(
            "${workflow_name}: refold target '${target_file.name}' contains entities/bonds unsupported by " +
            "${conflicts.join('; ')}. Remove the incompatible engine(s) from --refold_with or pass " +
            "--refold_drop_unsupported_entities to allow a best-effort refold without them."
        )
    }
}

/*
The engines to refold with, from --refold_with.

--refold_oracles named the same thing and is still accepted, folded into the list
rather than running a second path beside it.
*/
def refoldEngines(Map params, String workflow_name, log_handle) {
    def engines = foldValidationParseMethods(params.refold_with ?: '')
    if (params.refold_oracles) {
        log_handle.warn(
            "${workflow_name}: --refold_oracles is deprecated and will be removed; it is the " +
            "same thing as --refold_with, which takes a list of engines. Adding " +
            "'${params.refold_oracles}' to it."
        )
        engines = (engines + foldValidationParseMethods(params.refold_oracles)).unique()
    }
    refoldPreflightCheck(params, engines, workflow_name)
    return engines
}

/*
The selection controls as one map, for SELECT_FOR_REFOLD.

Deprecated spellings fold in here so that each workflow's call site reads the same.
--refold_af2ig_filters was rfd's name for the threshold gate back when only rfd had
one; --refold_oracles_max was a second name for the cap.
*/
def refoldSelection(Map params, String workflow_name, log_handle) {
    def filter = params.refold_filter
    if (params.refold_af2ig_filters) {
        log_handle.warn(
            "${workflow_name}: --refold_af2ig_filters is deprecated; use --refold_filter, " +
            'which selects designs for refolding in every workflow.'
        )
        filter = filter ?: params.refold_af2ig_filters
    }

    def max = params.refold_max
    if (params.refold_oracles_max) {
        log_handle.warn("${workflow_name}: --refold_oracles_max is deprecated; use --refold_max.")
        max = max ?: params.refold_oracles_max
    }

    return [filter: filter, sort_by: params.refold_sort_by, max: max]
}

// One row of the selection report: what was known about a design and what happened to it.
def refoldReportRow(String design_id, Map scores, Map sort, boolean selected, Integer rank_position) {
    def sort_value = sort ? (refoldNumeric(scores?.get(sort.key))?.toString() ?: '') : ''
    return [
        design_id,
        selected ? 'selected' : 'rejected',
        rank_position == null ? '' : rank_position.toString(),
        sort ? sort.key : '',
        sort_value,
    ].join('\t')
}
