include { foldNamingFlatSubdir; foldNamingFlatPrefix; foldNamingIsModelStructure } from '../fold/common/fold_naming'
include { foldParams } from '../fold/common/fold_params'

process BOLTZ {
    label 'gpu'

    tag "${meta.id}${meta.fold_batch ? " batch${meta.fold_batch}" : ''}${meta.msa_depth_tag ? " msa${meta.msa_depth_tag}" : ''}"
    container 'ghcr.io/australian-protein-design-initiative/containers/boltz:v2.2.1-2'
    // Recursive /** so each nested file is its own publish item. A directory
    // output is a single item - saveAs never sees *_model_N.cif inside it, so
    // the fold/predictions gather would publish nothing (same pattern as
    // modules/local/fold/af2/alphafold2.nf and modules/local/fold/rf3/rf3_fold.nf).
    publishDir(
        path: { "${params.outdir}/${step_name}" },
        mode: 'copy',
        saveAs: { filename ->
            if (!meta.fold_namespaced) { return filename }
            def msa_bit = meta.msa_depth_tag ? "_msa_${meta.msa_depth_tag}" : ''
            return "batch_${meta.fold_batch}${msa_bit}/${filename}"
        }
    )
    // Second publishDir (fold / fold_pulldown): gather per-sample structures
    // into the shared flat <outdir>/<fold_publish_dir>/predictions/ dir with a
    // boltz_ prefix. Gated on step_name ending /boltz so other callers do
    // not also dump here.
    publishDir(
        path: "${params.outdir}/${params.fold_publish_dir ?: 'fold'}/predictions",
        mode: 'copy',
        saveAs: { filename ->
            if (!step_name.toString().endsWith('/boltz')) { return null }
            def bn = filename.toString().replaceFirst(/^.*\//, '')
            if (!foldNamingIsModelStructure('boltz', bn)) { return null }
            return "${foldNamingFlatSubdir(meta)}${foldNamingFlatPrefix('boltz', meta)}${bn}"
        }
    )
    // Sequence IDs used in each MSA depth job (when --msa_subsample is on).
    publishDir(
        path: "${params.outdir}/${params.fold_publish_dir ?: 'fold'}/msa_ids",
        mode: 'copy',
        pattern: '*_ids.txt',
        saveAs: { filename ->
            step_name.toString().endsWith('/boltz') ? filename : null
        }
    )

    input:
    tuple val(meta), path(yaml_file), path(target_msa), path(binder_msa)
    path templates
    val step_name
    // pdb | cif | mmcif — callers hardcode this (fold.nf -> cif).
    // File suffix is .cif for cif/mmcif; Boltz CLI uses --output_format mmcif for those.
    val output_format

    output:
    path ("boltz_results_${yaml_file.baseName}/**"), emit: results
    tuple val(meta), path("boltz_results_${yaml_file.baseName}/predictions/${yaml_file.baseName}/${yaml_file.baseName}_model_0.${ output_format.toString().toLowerCase() in ['cif', 'mmcif'] ? 'cif' : 'pdb' }"), emit: pdb
    // All per-sample structures (model_0..N-1); used by Engens / channel consumers.
    tuple val(meta), path("boltz_results_${yaml_file.baseName}/predictions/${yaml_file.baseName}/${yaml_file.baseName}_model_*.${ output_format.toString().toLowerCase() in ['cif', 'mmcif'] ? 'cif' : 'pdb' }"), emit: structure_all
    tuple val(meta), path("boltz_results_${yaml_file.baseName}/predictions/${yaml_file.baseName}/confidence_${yaml_file.baseName}_model_0.json"), emit: confidence_json
    // All per-sample confidence JSONs (model_0..N-1 when --diffusion_samples/-n_predictions > 1);
    // collapses to just model_0 for the default single-sample case, so this is
    // a non-breaking superset of confidence_json above.
    tuple val(meta), path("boltz_results_${yaml_file.baseName}/predictions/${yaml_file.baseName}/confidence_${yaml_file.baseName}_model_*.json"), emit: confidence_json_all
    tuple val(meta), path("boltz_results_${yaml_file.baseName}/predictions/${yaml_file.baseName}/*_ipsae.tsv"), emit: ipsae_tsv
    // The per-sample PAE matrices. Boltz's confidence JSON has no PAE of its own, so
    // the mean PAE that every other engine reports is read from these (see
    // bin/parse_boltz_confidence.py --pae-npz); ipsae.py already reads the same files.
    tuple val(meta), path("boltz_results_${yaml_file.baseName}/predictions/${yaml_file.baseName}/pae_${yaml_file.baseName}_model_*.npz"), emit: pae_npz
    tuple val(meta), path("boltz_results_${yaml_file.baseName}/predictions/${yaml_file.baseName}/*_ipsae_byres.tsv"), emit: ipsae_byres_tsv
    path("*_ids.txt"), emit: msa_ids, optional: true

    script:
    def use_msa_server_flag = foldParams(params, 'use_msa_server') ? '--use_msa_server' : ''
    def args = task.ext.args ?: ''
    // Dataloader workers. A duplicate --num_workers in ext.args would not win, so this is a
    // parameter: on some platforms the workers deadlock and the run sits at 0% GPU forever.
    def num_workers = params.boltz_num_workers != null ? (params.boltz_num_workers as int) : task.cpus
    // fold.nf's --boltz_* knobs are resolved here in the module (reading params /
    // meta) rather than via a withName ext.args closure: ext.args set on the
    // subworkflow-qualified `BOLTZ_FOLD:BOLTZ` selector is silently dropped once
    // the m3 profile layers in its broad `withName: BOLTZ` selector (a Nextflow
    // profile-merge quirk). Per-job sample count and seed come from meta when
    // BOLTZ_FOLD fans --n_predictions across --boltz_batch_size jobs; params
    // remain unset for callers that do not fan out (no flag added - a no-op).
    def diffusion_samples = meta.fold_batch_size ?: foldParams(params, 'boltz_batch_size')
    def seed = meta.boltz_seed != null ? meta.boltz_seed : foldParams(params, 'boltz_seed')
    // Not truthiness: seed 0 is a seed. `--boltz_seed false` is the opt-out sentinel.
    def seed_flag = (seed == null || seed instanceof Boolean) ? '' : "--seed ${seed}"
    def fmt = output_format.toString().toLowerCase()
    def out_fmt = (fmt in ['cif', 'mmcif']) ? 'cif' : 'pdb'
    // Boltz CLI value for mmCIF is 'mmcif' (files are still written as .cif).
    def out_fmt_cli = out_fmt == 'cif' ? 'mmcif' : 'pdb'
    def boltz_recycling = foldParams(params, 'boltz_recycling')
    def boltz_sampling_steps = foldParams(params, 'boltz_sampling_steps')
    def boltz_flags = [
        boltz_recycling ? "--recycling_steps ${boltz_recycling}" : '',
        diffusion_samples ? "--diffusion_samples ${diffusion_samples}" : '',
        boltz_sampling_steps ? "--sampling_steps ${boltz_sampling_steps}" : '',
        seed_flag,
    ].findAll { it }.join(' ')
    def do_subsample = meta.msa_max_seq != null
    def write_msa_ids = meta.msa_depth_tag != null
    def batch_bit = meta.fold_namespaced ? "batch${meta.fold_batch}_" : ''
    def msa_ids_file = write_msa_ids \
        ? "boltz_${batch_bit}msa${meta.msa_depth_tag}_${meta.id}_ids.txt" \
        : ''
    """
    set -euo pipefail

    # Optional CF-random-style MSA subsample (overwrite staged binder a3m in place)
    if [[ "${do_subsample}" == "true" ]]; then
        python3 ${projectDir}/bin/fold/subsample_a3m.py \
            --a3m "${binder_msa}" \
            --max-seq ${meta.msa_max_seq} \
            --max-extra-seq ${meta.msa_max_extra_seq} \
            --seed ${meta.msa_subsample_seed} \
            -o subsampled.a3m \
            --ids-output "${msa_ids_file}"
        rm -f "${binder_msa}"
        mv subsampled.a3m "${binder_msa}"
    elif [[ "${write_msa_ids}" == "true" ]]; then
        python3 ${projectDir}/bin/fold/subsample_a3m.py \
            --a3m "${binder_msa}" \
            --ids-only \
            --ids-output "${msa_ids_file}"
    fi

    # Claim a GPU for this task's lifetime, then record which card we got
    # (bin/gpu_lock.sh). The claim is required, and fails the task if it cannot
    # be made. The recording is diagnostic, and must never fail the task -- the
    # `|| true` also suspends `set -e` for the whole function body, so nothing
    # inside it can abort the script either.
    if [[ -n "${params.gpu_devices}" ]]; then
        source ${projectDir}/bin/gpu_lock.sh
        nfbd_acquire_gpu "${params.gpu_devices}" "${params.gpu_lock_dir ?: workDir.toString() + '/.gpu_locks'}" ${task.ext.gpu_slots ?: params.gpu_slots_per_device} ${params.gpu_lock_timeout} || exit 1
    else
        source ${projectDir}/bin/gpu_lock.sh || true
        nfbd_warn_unallocated_gpu || true
    fi
    nfbd_record_gpu_trace "${params.gpu_trace_dir ?: workDir.toString() + '/.gpu_trace'}" "${task.process}" || true

    # Boltz model weights are stored in our container
    export BOLTZ_CACHE=/app/boltz/cache

    # Create various tmp/cache directories that are expected to be in \$HOME by default
    export NUMBA_CACHE_DIR="\$(pwd)/.numba_cache"
    mkdir -p \$NUMBA_CACHE_DIR
    export XDG_CONFIG_HOME="\$(pwd)/.config"
    mkdir -p \$XDG_CONFIG_HOME
    export TRITON_CACHE_DIR="\$(pwd)/.triton_cache"
    mkdir -p \$TRITON_CACHE_DIR

    # Prevent Python from using ~/.local/lib/ packages mounted inside the container
    export PYTHONNOUSERSITE=1

    # We could autodetect if we have a GPU, but lets leave this up to task.ext.args
    # instead of using --accelerator \${ACCELERATOR} \
    # if nvidia-smi >/dev/null 2>&1; then
    #    ACCELERATOR=gpu
    # else
    #     ACCELERATOR=cpu
    # fi

    BOLTZ_PREDICT_LOG=.boltz_predict_console.log
    rm -f "\$BOLTZ_PREDICT_LOG"
    set +e
    boltz predict \
        ${args} \
        ${boltz_flags} \
        ${use_msa_server_flag} \
        --preprocessing-threads ${task.cpus} \
        --num_workers ${num_workers} \
        --output_format ${out_fmt_cli} \
        ${yaml_file} 2>&1 | tee "\$BOLTZ_PREDICT_LOG"
    boltz_rc=\${PIPESTATUS[0]}
    set -e
    if grep -qF 'ran out of memory, skipping batch' "\$BOLTZ_PREDICT_LOG"; then
        echo 'BOLTZ: Boltz logged GPU OOM (batch skipped); failing.' >&2
        exit 1
    fi
    if [[ "\$boltz_rc" -ne 0 ]]; then
        exit "\$boltz_rc"
    fi

    # Run ipSAE once per diffusion sample. Globbing pae_*.npz + structure into a
    # single ipsae.py call only works when there is exactly one model (ipsae.py
    # takes one pae + one structure positionally); with --diffusion_samples > 1
    # (e.g. via --n_predictions) there are N of each, so loop and pair each pae
    # npz with its matching structure and confidence JSON by model index. For the
    # single-sample default this loops exactly once - identical to before.
    for pae in boltz_results_*/predictions/*/pae_*.npz; do
        d=\$(dirname "\$pae")
        model=\$(basename "\$pae" .npz)      # pae_<name>_model_<i>
        model=\${model#pae_}                 # <name>_model_<i>
        python3 ${projectDir}/bin/ipsae.py \\
            --update-summary "\$d/confidence_\${model}.json" \\
            --format boltz \\
            "\$pae" "\$d/\${model}.${out_fmt}" 10 10
    done
    """
}
