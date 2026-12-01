// RFD4-Proteina as an inverse-folding engine for --method inverse_fold.
//
// `generation=inverse_folding` holds the input backbone completely fixed and resamples
// sequence and side chains, which is partial diffusion with no backbone noise at all.
// The metrics group is dropped (`~metrics`): it exists to refold designs with an inline
// oracle, and this workflow refolds with its own --refold_with stack instead.
//
// https://rfd4-proteina.org/latest/how-to/partial-diffusion.html#inverse-folding
process RFD4_INVERSE_FOLD {
    label 'gpu'

    tag "${meta.id}/${meta.variant}"

    container 'ghcr.io/australian-protein-design-initiative/containers/rfd4-proteina:0.0.3-6306a21_nv-cuda13'

    publishDir path: { "${params.outdir}/${meta.publish_subdir}/cifs" }, pattern: 'designs/*', mode: 'copy', saveAs: { fn -> file(fn).name }

    input:
    tuple val(meta), path(structure), path(config_spec)

    output:
    tuple val(meta), path('designs/*'), emit: designs
    tuple val(meta), path("${meta.id}_rfd4_if_designs.tsv"), emit: design_table

    script:
    def hydra_args = meta.hydra_args ?: ''
    """
    set -euo pipefail

    if [[ ${params.require_gpu} == "true" ]]; then
        if ! command -v nvidia-smi >/dev/null 2>&1; then
            echo "nvidia-smi not found / no NVIDIA driver detected! Failing fast rather than going slow (since --require_gpu=true; set --require_gpu false to bypass)"
            exit 1
        fi

        if [[ \$(nvidia-smi -L) =~ "No devices found" ]]; then
            echo "No GPU detected! Failing fast rather than going slow (since --require_gpu=true)"
            exit 1
        fi

        nvidia-smi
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

    # Caches that default to \$HOME, which is not writable in every container runtime
    export TORCHINDUCTOR_CACHE_DIR="\$(pwd)/.inductor_cache"
    export TRITON_CACHE_DIR="\$(pwd)/.triton_cache"
    export CUEQ_TRITON_CACHE_DIR="\$(pwd)/.cuequivariance_triton_cache"
    export XDG_CONFIG_HOME="\$(pwd)/.config"
    mkdir -p "\$TORCHINDUCTOR_CACHE_DIR" "\$TRITON_CACHE_DIR" "\$CUEQ_TRITON_CACHE_DIR" "\$XDG_CONFIG_HOME"

    # Persistent compile caches, shared across tasks and runs (--rfd4_compile_cache_dir).
    # Neither the torch Mega-Cache blob nor the tokamax autotune results JAX writes are scoped
    # by GPU architecture, so scope both by compute capability here.
    COMPILE_CACHE_DIR="${params.rfd4_compile_cache_dir == null ? workDir.toString() + '/rfd4_compile_cache' : (params.rfd4_compile_cache_dir.toString().toLowerCase() in ['false', '0', ''] ? '' : params.rfd4_compile_cache_dir.toString())}"
    if [[ -n "\${COMPILE_CACHE_DIR}" ]]; then
        GPU_ARCH=\$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | head -n1 | tr -d ' .' || true)
        GPU_ARCH=\${GPU_ARCH:-unknown}
        mkdir -p "\${COMPILE_CACHE_DIR}/jax_sm\${GPU_ARCH}"
        export TORCH_COMPILE_CACHE_BLOB="\${COMPILE_CACHE_DIR}/torch_compile_sm\${GPU_ARCH}.blob"
        export AF3_JAX_CACHE_DIR="\${COMPILE_CACHE_DIR}/jax_sm\${GPU_ARCH}"
    fi

    # Weights and Biases is a hard dependency of rfproteina but has nothing to log to here
    export WANDB_MODE=disabled

    # RFD4-Proteina resolves a spec's input paths against the spec's own real directory,
    # which for the staged symlink is the task that wrote it. Rewrite it as a local file
    # so the paths resolve against the structures staged here.
    ${projectDir}/bin/rfd4_proteina/rfd4_config.py stage ${config_spec} -o staged_spec.json

    rfd4-generate \\
        inputs=staged_spec.json \\
        out_dir=rundir \\
        generation=inverse_folding \\
        num_replicates=${meta.n_designs} \\
        batch_size=${meta.batch_size} \\
        num_workers=${params.rfd4if_num_workers} \\
        seed=${meta.seed} \\
        hydra.run.dir=./hydra_outputs \\
        '~metrics' \\
        ${hydra_args} \\
        ${task.ext.args ?: ''}

    ${projectDir}/bin/rfd4_proteina/collect_rfd4_designs.py rundir \\
        --design-name "${meta.id}" \\
        --batch 0 \\
        --seed ${meta.seed} \\
        -o designs \\
        --tsv "${meta.id}_rfd4_if_designs.tsv"
    """
}

