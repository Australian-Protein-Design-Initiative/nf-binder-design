/*
FOLD_PULLDOWN_MSA: build per-sequence MSAs once, then fan out target x binder
pairs into the channel shapes FOLD_PREDICT expects.

No cross-chain MSA pairing: binders are treated as having no useful homologs.
MSA cost is O(N_target_chains + N_binders), not O(N x M). That amortisation is
why a refold runs through here rather than through FOLD, which would rebuild the
shared target MSA once per design - see plans/refold-whole-target-structure.md.

Both sides are ASSEMBLIES, not chains. meta.seqs holds one sequence per polymer
chain; each is searched separately and the pair FASTA is written target chains
first, in order, then the binder's chains, in order. Chain letters follow that
order, so a three-chain target with a two-chain designed binder gives chains A, B,
C to the target and D, E to the binder. A caller passing a single meta.seq gets a
one-chain assembly, unchanged.
*/

include { ALPHAFOLD2_JACKHMMER_MSA as JACKHMMER_TARGET } from '../../modules/local/fold/af2/alphafold2_jackhmmer_msa'
include { ALPHAFOLD2_JACKHMMER_MSA as JACKHMMER_BINDER } from '../../modules/local/fold/af2/alphafold2_jackhmmer_msa'
include { AF2_MSAS_TO_A3M as AF2_MSAS_TO_A3M_TARGET } from '../../modules/local/fold/af2/af2_msas_to_a3m'
include { AF2_MSAS_TO_A3M as AF2_MSAS_TO_A3M_BINDER } from '../../modules/local/fold/af2/af2_msas_to_a3m'
include { MMSEQS_COLABFOLDSEARCH as MMSEQS_TARGET } from '../../modules/local/common/mmseqs_colabfoldsearch'
include { MMSEQS_COLABFOLDSEARCH as MMSEQS_BINDER } from '../../modules/local/common/mmseqs_colabfoldsearch'
include { ANNOTATE_MSA as ANNOTATE_MSA_TARGET } from '../../modules/local/fold/common/annotate_msa'
include { ANNOTATE_MSA as ANNOTATE_MSA_BINDER } from '../../modules/local/fold/common/annotate_msa'
include { SINGLE_SEQ_A3M as SINGLE_SEQ_A3M_TARGET } from '../../modules/local/fold/common/single_seq_a3m'
include { SINGLE_SEQ_A3M as SINGLE_SEQ_A3M_BINDER } from '../../modules/local/fold/common/single_seq_a3m'
include { FOLD_ASSEMBLE_AF2_MULTIMER_MSAS } from '../../modules/local/fold/af2/fold_assemble_af2_multimer_msas'
include { SPLIT_COMPLEX_FASTA } from '../../modules/local/fold/common/split_complex_fasta'
include { SPLIT_COMPLEX_FASTA as SPLIT_BINDER_FASTA } from '../../modules/local/fold/common/split_complex_fasta'
include { foldIdsSanitize } from '../../modules/local/fold/common/fold_ids'
include { foldParams; foldParamsNameFor } from '../../modules/local/fold/common/fold_params'

def pickPrimaryA3m(meta, a3m) {
    def files = (a3m instanceof List) ? a3m : [a3m]
    return files.find { it.name == "${meta.id}.a3m" } \
        ?: files.find { it.toString().contains('result') } \
        ?: files[0]
}

def foldChainLetter(i) {
    return "${((('A' as char) as int) + i) as char}".toString()
}

// One MSA search unit per chain of an assembly, in assembly order. Used for both
// axes: `id_key` is the field the per-chain metas carry their assembly's id in, so
// the grouping that rebuilds the bundle keys on 'target_id' or 'binder_id' and the
// two never collide when a binder and a target share an id.
//
// ponytail: identical chains of a homo-oligomeric assembly are searched once each
// rather than once per distinct sequence. The saving would be real but needs a
// representative/fan-out keying that -resume has to stay stable across; the
// amortisation that matters (one search per chain for the WHOLE run, not one per
// design) is already here. Dedup by sequence if a homo-oligomer target shows up.
def assemblyChainMetas(meta, id_key) {
    def n = meta.seqs.size()
    // Merged onto the caller's meta rather than built fresh, so anything a caller
    // put there (and the MSA processes read) survives the split.
    return (0..<n).collect { i ->
        meta + [
            // A single-chain assembly keeps the plain id, so every existing
            // two-chain run keeps its work directories and -resume still hits.
            id: n > 1 ? "${meta.id}.chain_${foldChainLetter(i)}".toString() : meta.id.toString(),
            (id_key): meta.id.toString(),
            chain_index: i,
            chain_id: foldChainLetter(i),
            total_chains: n,
            n_chains: 1,
            seq: meta.seqs[i],
        ]
    }
}

def targetChainMetas(meta) {
    return assemblyChainMetas(meta, 'target_id')
}

def binderChainMetas(meta) {
    return assemblyChainMetas(meta, 'binder_id')
}

// groupTuple() emits in arrival order, not chain order, so every per-target
// bundle is reordered by chain_index before it reaches a generator - a swapped
// pair of chains would silently fold a different complex.
def orderByChainIndex(idxs, items) {
    return (0..<idxs.size()).toList().sort { idxs[it] }.collect { items[it] }
}

workflow FOLD_PULLDOWN_MSA {
    take:
    ch_targets // tuple(meta, fasta)  meta: [id, seq]
    ch_binders // tuple(meta, fasta)
    methods    // List<String>
    msa_method // 'jackhmmer_af2' | 'mmseqs2_colabfold'

    main:
    // Read once into locals. Besides saying it once, this keeps every later use off
    // the `params` object: on 24.04.3 a workflow body that passes bare `params` to a
    // function inside an `if` and again inside a `def` initialiser fails to compile
    // with "Variable `params` already defined in the process scope".
    def create_binder_msa = foldParams(params, 'create_binder_msa')
    def create_target_msa = foldParams(params, 'create_target_msa')
    def target_msa = foldParams(params, 'target_msa')
    def fold_templates = foldParams(params, 'templates')
    def create_binder_msa_flag = foldParamsNameFor(params, 'create_binder_msa')
    def create_target_msa_flag = foldParamsNameFor(params, 'create_target_msa')
    def target_msa_flag = foldParamsNameFor(params, 'target_msa')

    // af2_mono consumes exactly the same assembled AF2 input as af2 - it differs only in
    // how features.pkl is built inside the task - so it must switch this on too. Gating on
    // 'af2' alone made `--methods af2_mono` (without af2) skip FOLD_ASSEMBLE_AF, leaving
    // ALPHAFOLD2_MONO with an empty channel: zero predictions, exit 0, no warning.
    def need_af2 = ('af2' in methods) || ('af2_mono' in methods)
    // ESMFold2 needs none when --esmfold2_single_sequence folds from sequence alone.
    def need_annotate = ('boltz' in methods) || ('rf3' in methods) || ('protenix' in methods) || ('af3' in methods) \
        || ('openfold3' in methods) || ('chai1' in methods) || (('esmfold2' in methods) && !foldParams(params, 'esmfold2_single_sequence'))
    def pub = "${params.fold_publish_dir ?: 'fold'}/msa"

    // Per-chain ids flow raw into jackhmmer/mmseqs2/publishDir paths and into
    // shell command lines (e.g. `--pair-id '${meta.id}'`); a raw FASTA header
    // such as a UniProt 'sp|Q9NZQ7|PD1L1_HUMAN' id is unsafe there. Sanitise
    // once, up front, and keep the original header on meta.orig_id for
    // anything that wants it back (nothing currently does).
    // meta.seqs is the assembly: a caller that still passes a single meta.seq (a
    // one-chain target from --targets) becomes a one-chain assembly, unchanged.
    ch_targets = ch_targets.map { meta, fasta ->
        [
            meta + [
                id: foldIdsSanitize(meta.id),
                orig_id: meta.id.toString(),
                seqs: (meta.seqs ?: [meta.seq]) as List,
            ],
            fasta,
        ]
    }
    // A binder is an assembly too: meta.seqs holds one sequence per designed chain,
    // and a caller that still passes a single meta.seq becomes a one-chain assembly,
    // unchanged.
    ch_binders = ch_binders.map { meta, fasta ->
        [
            meta + [
                id: foldIdsSanitize(meta.id),
                orig_id: meta.id.toString(),
                seqs: (meta.seqs ?: [meta.seq]) as List,
            ],
            fasta,
        ]
    }
    if (create_binder_msa && !need_annotate) {
        // AF2/af2_mono always write chain B query-only (assemble_af2_multimer_msas.py
        // copy_or_query(..., force_query_only=True)) - no selected engine reads a
        // binder MSA, so building one is wasted jackhmmer/mmseqs2 work.
        log.warn(
            "fold_pulldown: --${create_binder_msa_flag} is set but --methods (${methods.join(',')}) " +
            "only includes AF2/af2_mono, which always fold the binder chain query-only; " +
            "binder MSA search is skipped."
        )
    }
    def empty_msa = file("${projectDir}/assets/dummy_files/empty")
    // Distinct stub for the target_a3m slot: FOLD_ASSEMBLE_AF2_MULTIMER_MSAS
    // declares path(target_msa_dir), path(target_a3m) - staging the SAME file
    // (same basename 'empty') for both is a Nextflow input file name collision.
    def empty_target_a3m = file("${projectDir}/assets/dummy_files/empty_target_a3m")

    // ---------------- target chains ----------------
    // Each target polymer chain is its own search unit. A one-chain target keeps the
    // caller's own FASTA file so its work dir hash is unchanged; a multi-chain one is
    // split by the same process the fold.nf multimer path uses.
    SPLIT_COMPLEX_FASTA(
        ch_targets
            .filter { meta, _fasta -> meta.seqs.size() > 1 }
            .map { meta, fasta -> [meta + [n_chains: meta.seqs.size()], fasta] }
    )

    ch_target_chains = ch_targets
        .filter { meta, _fasta -> meta.seqs.size() == 1 }
        .map { meta, fasta -> [targetChainMetas(meta)[0], fasta] }
        .mix(
            SPLIT_COMPLEX_FASTA.out.chains.flatMap { meta, files ->
                def fs = ((files instanceof List) ? files : [files]).sort { it.name }
                def metas = targetChainMetas(meta)
                fs.withIndex().collect { f, i -> [metas[i], f] }
            }
        )

    // ---------------- target a3m (+ optional AF2 msas dir) ----------------
    ch_target_a3m = Channel.empty()        // tuple(chain_meta, chain_fasta, a3m)
    ch_target_af2_msas = Channel.empty()   // tuple(target_id, total_chains, chain_index, msas_dir)

    // An MSA built elsewhere, handed in rather than searched for. The target is one
    // sequence shared by every pair, so one A3M covers the whole run: its first record
    // must be that target sequence, since the engines read the rest of the file as
    // aligned to it. Searching for an MSA and supplying one are alternatives, not a
    // pair, so asking for both is an error rather than a silent preference.
    def external_target_a3m = target_msa
        ? file(target_msa, checkIfExists: true)
        : null
    if (external_target_a3m && create_target_msa) {
        error(
            "--${target_msa_flag} and --${create_target_msa_flag} are alternatives: one supplies the " +
            'target MSA, the other searches for it. Set only one.'
        )
    }

    // Nothing reads a target MSA when every selected engine folds from sequence
    // alone (esmfold2_fast, single-sequence esmfold2), so skip the search.
    def search_target_msa = create_target_msa && (need_af2 || need_annotate)

    if (external_target_a3m) {
        // One file, so it can only describe one target chain. Refolding always has
        // exactly one target; a pulldown over several would otherwise hand every
        // target the same alignment, which is wrong everywhere but the one it was
        // built for, and a multi-chain target would get its chain A MSA on every chain.
        ch_targets.count().subscribe { n ->
            if (n > 1) {
                error(
                    "--${target_msa_flag} is a single A3M, but there are ${n} targets. " +
                    'It can only describe one of them. Run one target at a time, or ' +
                    "use --${create_target_msa_flag}."
                )
            }
        }
        ch_targets.subscribe { meta, _fasta ->
            if (meta.seqs.size() > 1) {
                error(
                    "--${target_msa_flag} is a single A3M, but target ${meta.id} has " +
                    "${meta.seqs.size()} chains and each needs its own alignment. " +
                    "Use --${create_target_msa_flag}, or refold against a single chain."
                )
            }
        }
        ch_target_a3m = ch_target_chains.map { cmeta, fasta ->
            [cmeta, fasta, external_target_a3m]
        }
    }
    else if (search_target_msa && msa_method == 'jackhmmer_af2') {
        ch_tin = ch_target_chains.map { cmeta, fasta ->
            [cmeta + [af2_force_monomer_msa: true], fasta]
        }
        JACKHMMER_TARGET(ch_tin)
        ch_target_af2_msas = JACKHMMER_TARGET.out.msa
            .map { cmeta, _fasta, msas -> [cmeta.target_id, cmeta.total_chains, cmeta.chain_index, msas] }
        AF2_MSAS_TO_A3M_TARGET(JACKHMMER_TARGET.out.msa)
        ch_target_a3m = AF2_MSAS_TO_A3M_TARGET.out.a3m
    }
    else if (search_target_msa && msa_method == 'mmseqs2_colabfold') {
        def envdb = foldParams(params, 'use_remote_server') ? file("${projectDir}/assets/dummy_files/empty") : file(params.colabfold_envdb)
        def uniref30_db = foldParams(params, 'use_remote_server') ? file("${projectDir}/assets/dummy_files/empty") : file(params.uniref30)
        MMSEQS_TARGET(ch_target_chains, foldParams(params, 'use_remote_server'), envdb, uniref30_db, "${pub}/mmseqs2_colabfold")
        ch_target_a3m = ch_target_chains.join(MMSEQS_TARGET.out.a3m).map { cmeta, fasta, a3m ->
            [cmeta, fasta, pickPrimaryA3m(cmeta, a3m)]
        }
    }
    else {
        SINGLE_SEQ_A3M_TARGET(ch_target_chains)
        ch_target_a3m = SINGLE_SEQ_A3M_TARGET.out.a3m
    }

    // ---------------- binder chains ----------------
    // Same split as the target axis: a multi-chain designed binder is one search unit
    // per chain. A one-chain binder keeps the caller's own FASTA so its work dir hash
    // - and every existing run's -resume - is unchanged.
    SPLIT_BINDER_FASTA(
        ch_binders
            .filter { meta, _fasta -> meta.seqs.size() > 1 }
            .map { meta, fasta -> [meta + [n_chains: meta.seqs.size()], fasta] }
    )

    ch_binder_chains = ch_binders
        .filter { meta, _fasta -> meta.seqs.size() == 1 }
        .map { meta, fasta -> [binderChainMetas(meta)[0], fasta] }
        .mix(
            SPLIT_BINDER_FASTA.out.chains.flatMap { meta, files ->
                def fs = ((files instanceof List) ? files : [files]).sort { it.name }
                def metas = binderChainMetas(meta)
                fs.withIndex().collect { f, i -> [metas[i], f] }
            }
        )

    // ---------------- binder a3m ----------------
    ch_binder_a3m = Channel.empty()

    // Gated on need_annotate too: AF2/af2_mono always write chain B query-only
    // (see the --create_binder_msa warning above), so when they are the only
    // selected engines, building a binder MSA is pure wasted search cost.
    if (create_binder_msa && need_annotate && msa_method == 'jackhmmer_af2') {
        ch_bin = ch_binder_chains.map { cmeta, fasta ->
            [cmeta + [af2_force_monomer_msa: true], fasta]
        }
        JACKHMMER_BINDER(ch_bin)
        AF2_MSAS_TO_A3M_BINDER(JACKHMMER_BINDER.out.msa)
        ch_binder_a3m = AF2_MSAS_TO_A3M_BINDER.out.a3m
    }
    else if (create_binder_msa && need_annotate && msa_method == 'mmseqs2_colabfold') {
        def envdb2 = foldParams(params, 'use_remote_server') ? file("${projectDir}/assets/dummy_files/empty") : file(params.colabfold_envdb)
        def uniref30_db2 = foldParams(params, 'use_remote_server') ? file("${projectDir}/assets/dummy_files/empty") : file(params.uniref30)
        MMSEQS_BINDER(ch_binder_chains, foldParams(params, 'use_remote_server'), envdb2, uniref30_db2, "${pub}/mmseqs2_colabfold")
        ch_binder_a3m = ch_binder_chains.join(MMSEQS_BINDER.out.a3m).map { cmeta, fasta, a3m ->
            [cmeta, fasta, pickPrimaryA3m(cmeta, a3m)]
        }
    }
    else {
        SINGLE_SEQ_A3M_BINDER(ch_binder_chains)
        ch_binder_a3m = SINGLE_SEQ_A3M_BINDER.out.a3m
    }

    // ---------------- pair meta + FASTA (always) ----------------
    ch_pair_meta = ch_targets.combine(ch_binders)
        .map { tmeta, _tfasta, bmeta, _bfasta ->
            // ch_targets/ch_binders meta.id is already sanitised, above.
            def tid = tmeta.id.toString()
            def bid = bmeta.id.toString()
            def pair_id = "${tid}_and_${bid}"
            def n_target_chains = tmeta.seqs.size()
            def n_binder_chains = bmeta.seqs.size()
            def target_letters = (0..<n_target_chains).collect { i -> foldChainLetter(i) }
            // The binder's chains follow the target's, in design order.
            def binder_letters = (0..<n_binder_chains).collect { i ->
                foldChainLetter(n_target_chains + i)
            }
            // A one-chain target names its record after the target itself, as it
            // always has; a multi-chain one keeps the per-chain record names so a
            // header still says which design chain it came from.
            def target_names = n_target_chains > 1 \
                ? ((tmeta.chain_names ?: target_letters.collect { l -> "${tid}_${l}" }) as List)
                    .collect { nm -> foldIdsSanitize(nm) } \
                : [tid]
            // As for the target: a one-chain binder names its record after the binder
            // itself, so every existing two-chain pair FASTA is byte-identical.
            def binder_names = n_binder_chains > 1 \
                ? ((bmeta.chain_names ?: binder_letters.collect { l -> "${bid}_${l}" }) as List)
                    .collect { nm -> foldIdsSanitize(nm) } \
                : [bid]
            def pair_meta = [
                id: pair_id,
                target: tid,
                binder: bid,
                n_chains: n_target_chains + n_binder_chains,
                target_seqs: tmeta.seqs,
                target_names: target_names,
                binder_seqs: bmeta.seqs,
                binder_names: binder_names,
                pred_target_chains: target_letters,
                pred_binder_chains: binder_letters,
            ]
            // Which subdirectory of predictions/ this lands in. Taken from the target
            // because ch_targets feeds only the co-fold, while ch_binders is also
            // folded on its own; REFOLD sets it so the two end up in
            // predictions/complex and predictions/monomer rather than jumbled
            // together. Added only when set, so that a fold_pulldown run - which
            // never sets it - keeps the meta it has always had, and its task hashes
            // with it.
            if (tmeta.fold_predictions_subdir) {
                pair_meta = pair_meta + [fold_predictions_subdir: tmeta.fold_predictions_subdir]
            }
            if (tmeta.containsKey('spec_binder_chains')) {
                pair_meta = pair_meta + [spec_binder_chains: tmeta.spec_binder_chains]
            }
            // The binder is always the last chain; when its MSA is not being built
            // (see --create_binder_msa above), engines that honour this flag (e.g.
            // Boltz --use_msa_server) should keep it query-only rather than
            // fetching a server MSA the pulldown never asked for.
            if (!create_binder_msa) {
                pair_meta.query_only_chains = binder_letters
            }
            // The target chains come first; the binder is only templated with
            // --binder_templates.
            if (fold_templates && !foldParams(params, 'binder_templates')) {
                pair_meta.template_chains = target_letters
            }
            [pair_meta, tmeta.id.toString(), bmeta.id.toString()]
        }

    ch_pair_fasta = ch_pair_meta
        .map { pmeta, tid, bid ->
            // Target chains in assembly order, then the binder's chains in design
            // order. Every complex generator assigns chain ids positionally from this
            // order, which is what pred_target_chains/pred_binder_chains record.
            def target_records = (0..<pmeta.target_seqs.size()).collect { i ->
                ">${pmeta.target_names[i]}\n${pmeta.target_seqs[i]}\n"
            }.join('')
            def binder_records = (0..<pmeta.binder_seqs.size()).collect { i ->
                ">${pmeta.binder_names[i]}\n${pmeta.binder_seqs[i]}\n"
            }.join('')
            [pmeta.id, target_records + binder_records]
        }
        .collectFile { id, content ->
            ["${id}.fasta", content]
        }
        .map { f -> [f.baseName, f] }

    ch_pairs_base = ch_pair_meta
        .map { pmeta, tid, bid -> [pmeta.id, pmeta, tid, bid] }
        .join(ch_pair_fasta)
        .map { _id, pmeta, tid, bid, fasta -> [pmeta, fasta, tid, bid] }

    ch_pairs_tsv = ch_pairs_base.map { pmeta, _fasta, _tid, _bid ->
        "${pmeta.id}\t${pmeta.target}\t${pmeta.binder}\n"
    }

    // ---------------- annotate + engine channels ----------------
    ch_for_boltz = Channel.empty()
    ch_for_rf3 = Channel.empty()
    ch_for_protenix = Channel.empty()

    if (need_annotate) {
        // chain_id / chain_index already ride on the per-chain target meta.
        ANNOTATE_MSA_TARGET(ch_target_a3m)
        // The binder's chains are labelled from B, as the single binder chain always
        // was: chain ids in the folded complex are assigned positionally from the pair
        // FASTA, not from this label, so it only has to be distinct per chain. The
        // real pair-relative letter is not knowable here anyway - one binder's
        // rendered MSAs are shared by every pair it appears in, and those pairs can
        // have different numbers of target chains ahead of it.
        ANNOTATE_MSA_BINDER(
            ch_binder_a3m.map { cmeta, fasta, a3m ->
                def i = (cmeta.chain_index ?: 0) as int
                [cmeta + [chain_id: foldChainLetter(1 + i), chain_index: 1 + i], fasta, a3m]
            }
        )

        // One ordered bundle per target assembly, keyed by target id.
        ch_t_rend = ANNOTATE_MSA_TARGET.out.rendered
            .map { cmeta, rf3, pp, pu, bc ->
                [groupKey(cmeta.target_id, cmeta.total_chains as int), cmeta.target_id, cmeta.chain_index, rf3, pp, pu, bc]
            }
            .groupTuple()
            .map { _gk, tids, idxs, rf3s, pps, pus, bcs ->
                [
                    tids[0],
                    orderByChainIndex(idxs, rf3s),
                    orderByChainIndex(idxs, pps),
                    orderByChainIndex(idxs, pus),
                    orderByChainIndex(idxs, bcs),
                ]
            }
        // One ordered bundle per binder assembly, keyed by binder id - the same
        // groupTuple + reorder the target axis uses, for the same reason: a swapped
        // pair of chains would silently fold a different complex.
        ch_b_rend = ANNOTATE_MSA_BINDER.out.rendered
            .map { cmeta, rf3, pp, pu, bc ->
                [groupKey(cmeta.binder_id, cmeta.total_chains as int), cmeta.binder_id, cmeta.chain_index, rf3, pp, pu, bc]
            }
            .groupTuple()
            .map { _gk, bids, idxs, rf3s, pps, pus, bcs ->
                [
                    bids[0],
                    orderByChainIndex(idxs, rf3s),
                    orderByChainIndex(idxs, pps),
                    orderByChainIndex(idxs, pus),
                    orderByChainIndex(idxs, bcs),
                ]
            }

        // combine(by: 0), NOT join(): join() matches each key exactly once and drops
        // the rest, but this is inherently one-to-many - N_targets x N_binders pairs
        // share only N_targets rendered target MSAs and N_binders binder MSAs. With
        // join(), 27 pairs collapsed to 3 (one per target) and then to 1 (one per
        // binder), so the pulldown silently folded a SINGLE complex regardless of
        // input size. combine(by: 0) emits every pair whose key matches.
        ch_engine_pairs = ch_pairs_base
            .map { pmeta, fasta, tid, bid -> [tid, pmeta, fasta, bid] }
            .combine(ch_t_rend, by: 0)
            .map { tid, pmeta, fasta, bid, trf3s, tpps, tpus, tbcs ->
                [bid, pmeta, fasta, trf3s, tpps, tpus, tbcs]
            }
            .combine(ch_b_rend, by: 0)
            .map { bid, pmeta, fasta, trf3s, tpps, tpus, tbcs, brf3s, bpps, bpus, bbcs ->
                [pmeta, fasta, trf3s, tpps, tpus, tbcs, brf3s, bpps, bpus, bbcs]
            }

        // Target chains in order, then the binder's chains in order: the same order
        // as the pair FASTA, which is what every complex generator assigns its chain
        // ids from.
        ch_for_boltz = ch_engine_pairs.map { pmeta, fasta, _trf3s, _tpps, _tpus, tbcs, _brf3s, _bpps, _bpus, bbcs ->
            [pmeta, fasta, tbcs + bbcs]
        }
        ch_for_rf3 = ch_engine_pairs.map { pmeta, fasta, trf3s, _tpps, _tpus, _tbcs, brf3s, _bpps, _bpus, _bbcs ->
            [pmeta, fasta, trf3s + brf3s]
        }
        // Protenix takes all the paired files then all the unpaired ones; the
        // COMPLEX generator splits the list by filename suffix.
        ch_for_protenix = ch_engine_pairs.map { pmeta, fasta, _trf3s, tpps, tpus, _tbcs, _brf3s, bpps, bpus, _bbcs ->
            [pmeta, fasta, tpps + bpps + tpus + bpus]
        }
    }

    // ---------------- AF2 assemble ----------------
    ch_af2_in = Channel.empty()
    if (need_af2) {
        // Always stage both optional inputs; the unused slot is a SINGLE empty stub
        // rather than one per chain, because staging the same file N times is a
        // Nextflow filename collision. assemble_af2_multimer_msas.py reads a lone
        // dummy as "no MSAs for any target chain".
        // Prefer jackhmmer msas dirs when present; else ColabFold/mmseqs2 a3ms.
        ch_target_a3ms_by_id = ch_target_a3m
            .map { cmeta, _fasta, a3m ->
                [groupKey(cmeta.target_id, cmeta.total_chains as int), cmeta.target_id, cmeta.chain_index, a3m]
            }
            .groupTuple()
            .map { _gk, tids, idxs, a3ms -> [tids[0], orderByChainIndex(idxs, a3ms)] }

        ch_target_af2_msas_by_id = ch_target_af2_msas
            .map { tid, total, idx, msas -> [groupKey(tid, total as int), tid, idx, msas] }
            .groupTuple()
            .map { _gk, tids, idxs, dirs -> [tids[0], orderByChainIndex(idxs, dirs)] }

        if (external_target_a3m) {
            // Same slot the mmseqs2 branch uses: AF2 takes the target MSA as an a3m.
            ch_assemble_in = ch_pairs_base
                .map { pmeta, fasta, tid, _bid -> [tid, pmeta, fasta] }
                .combine(ch_target_a3ms_by_id, by: 0)
                .map { _tid, pmeta, fasta, a3ms ->
                    [pmeta, fasta, [empty_msa], a3ms]
                }
        }
        else if (create_target_msa && msa_method == 'jackhmmer_af2') {
            // combine(by: 0) not join() - see ch_engine_pairs above; every binder
            // paired with a given target must reuse that target's MSAs.
            ch_assemble_in = ch_pairs_base
                .map { pmeta, fasta, tid, _bid -> [tid, pmeta, fasta] }
                .combine(ch_target_af2_msas_by_id, by: 0)
                .map { _tid, pmeta, fasta, msas ->
                    [pmeta, fasta, msas, [empty_msa]]
                }
        }
        else if (create_target_msa && msa_method == 'mmseqs2_colabfold') {
            ch_assemble_in = ch_pairs_base
                .map { pmeta, fasta, tid, _bid -> [tid, pmeta, fasta] }
                .combine(ch_target_a3ms_by_id, by: 0)
                .map { _tid, pmeta, fasta, a3ms ->
                    [pmeta, fasta, [empty_msa], a3ms]
                }
        }
        else {
            ch_assemble_in = ch_pairs_base.map { pmeta, fasta, _tid, _bid ->
                [pmeta, fasta, [empty_msa], [empty_target_a3m]]
            }
        }
        FOLD_ASSEMBLE_AF2_MULTIMER_MSAS(ch_assemble_in)
        def a3m_stub = file("${projectDir}/assets/dummy_files/empty")
        ch_af2_in = FOLD_ASSEMBLE_AF2_MULTIMER_MSAS.out.msas
            .map { meta, fasta, msas -> [meta, fasta, msas, a3m_stub] }
    }

    emit:
    af2_in = ch_af2_in
    for_boltz = ch_for_boltz
    for_rf3 = ch_for_rf3
    for_protenix = ch_for_protenix
    for_af3 = ch_for_protenix // same bundle; AF3 re-renders pairing from the unpaired a3m
    for_openfold3 = ch_for_protenix // same bundle; OpenFold3 re-renders pairing likewise, Chai-1 reads it as-is
    // See FOLD_MSA: single-sequence ESMFold2 skips the MSA stage, so it takes the
    // per-pair FASTA plus a placeholder rather than an annotated bundle.
    for_esmfold2 = (('esmfold2' in methods) && foldParams(params, 'esmfold2_single_sequence')) \
        ? ch_pairs_base.map { pmeta, fasta, _tid, _bid -> [pmeta, fasta, file("${projectDir}/assets/dummy_files/empty")] } \
        : ch_for_protenix
    // ESMFold2-Fast has no MSA encoder, so it never takes (or triggers) an MSA.
    for_esmfold2_fast = ch_pairs_base.map { pmeta, fasta, _tid, _bid -> [pmeta, fasta, file("${projectDir}/assets/dummy_files/empty")] }
    pairs_rows = ch_pairs_tsv
}
