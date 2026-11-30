process RFD4_GENERATE {
    label 'gpu'

    tag "batch_${batch_index}"

    container 'ghcr.io/australian-protein-design-initiative/containers/rfd4-proteina:0.0.3-6306a21_nv-cuda13'

    // saveAs strips the task-local 'output/' prefix so designs land directly in designs/
    publishDir path: "${params.outdir}/rfd4_proteina/designs", pattern: 'output/*', mode: 'copy', saveAs: { fn -> file(fn).name }
    publishDir path: "${params.outdir}/rfd4_proteina/designs", pattern: 'rfd4_designs_batch*.tsv', mode: 'copy'
    // The raw rfd4-generate run directory, kept per batch: inference metrics, and each sample's
    // generated structure alongside the inline refold and its confidences. saveAs names the
    // directory, and interpolates a process input, so both it and path must be closures.
    publishDir path: { "${params.outdir}/rfd4_proteina/batches" }, pattern: 'rundir', mode: 'copy', saveAs: { "batch${batch_index}" }
    // The inline refolds, flattened out of the run directory and batch-prefixed so they do not
    // clobber each other. The subdirectory names the oracle weights the container refolded with.
    publishDir path: { "${params.outdir}/rfd4_proteina/refolded/${params.rfd4_refold_oracle}" }, pattern: 'refolded/*', mode: 'copy', saveAs: { fn -> file(fn).name }

    input:
    path config_spec
    path input_structures
    path(hydra_overrides, stageAs: 'hydra_overrides')
    val design_name
    val batch_index
    val n_replicates
    val batch_size
    val seed
    val extra_args

    output:
    path 'output/*', emit: cifs
    path "rfd4_designs_batch${batch_index}.tsv", emit: design_table
    path 'rundir/inference_metrics/per_example_metrics.csv', emit: per_example_metrics, optional: true
    path 'rundir', emit: rundir
    path 'refolded/*', emit: refolded, optional: true

    script:
    def nsteps_arg = params.rfd4_nsteps ? "generation.args.nsteps=${params.rfd4_nsteps}" : ''
    def recycle_arg = params.rfd4_recycle_strategy ? "recycle_strategy=${params.rfd4_recycle_strategy}" : ''
    def experiment = params.rfd4_inference_experiment ? params.rfd4_inference_experiment.toString() : ''
    def experiment_arg = experiment ? "inference_experiment=${experiment}" : ''
    // The quickstart preset does not compose the metrics group, and Hydra errors if an override
    // names a group that was never composed, so no metrics argument is passed there. Otherwise
    // the tag list selects the inline metrics, and false drops the group ('~metrics') so no
    // refolding oracle is constructed.
    def metrics_arg = experiment == 'quickstart'
        ? ''
        : (rfd4IsFalse(params.rfd4_metrics_tags) ? "'~metrics'" : "metrics_tags='[${params.rfd4_metrics_tags}]'")
    def compile_arg = rfd4IsFalse(params.rfd4_compile_lengths) ? 'compile_lengths=null' : ''
    def partial_arg = rfd4IsFalse(params.rfd4_partial_trajectory_fraction)
        ? ''
        : "generation.args.partial_trajectory_fraction_steps=${params.rfd4_partial_trajectory_fraction}"
    def inverse_folding_arg = rfd4IsFalse(params.rfd4_inverse_folding) ? '' : 'generation=inverse_folding'
    // Prepends the staged directory to Hydra's config search path, so configs it holds are
    // composed on top of the container's own. See assets/rfd4_proteina/hydra_overrides.
    def searchpath_arg = '"hydra.searchpath=[file://$(pwd)/hydra_overrides]"'
    def extra_args_str = extra_args ?: ''
    def spec_name = "${design_name}_b${batch_index}.json"
    // Gzipped after collection, so the flat designs/ and refolded/ copies stay uncompressed
    def gzip_batch = !rfd4IsFalse(params.rfd4_gzip_batch_cifs)
    def gzip_paths_arg = gzip_batch ? '--run-cifs-gzipped' : ''
    def gzip_cmd = gzip_batch ? "\n    find rundir -name '*.cif' -type f -print0 | xargs -0 -r gzip -f\n" : ''
    // null means the default under workDir; false (or '') disables the persistent caches,
    // so this cannot go through rfd4IsFalse, which treats null as false.
    def compile_cache_dir = params.rfd4_compile_cache_dir == null
        ? workDir.toString() + '/rfd4_compile_cache'
        : (rfd4IsFalse(params.rfd4_compile_cache_dir) ? '' : params.rfd4_compile_cache_dir.toString())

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
    # by GPU architecture, so scope both by compute capability here. TORCHINDUCTOR_CACHE_DIR
    # stays node-local above: it is many small files and does not belong on NFS/Lustre.
    COMPILE_CACHE_DIR="${compile_cache_dir}"
    if [[ -n "\${COMPILE_CACHE_DIR}" ]]; then
        GPU_ARCH=\$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | head -n1 | tr -d ' .' || true)
        GPU_ARCH=\${GPU_ARCH:-unknown}
        mkdir -p "\${COMPILE_CACHE_DIR}/jax_sm\${GPU_ARCH}"
        export TORCH_COMPILE_CACHE_BLOB="\${COMPILE_CACHE_DIR}/torch_compile_sm\${GPU_ARCH}.blob"
        export AF3_JAX_CACHE_DIR="\${COMPILE_CACHE_DIR}/jax_sm\${GPU_ARCH}"
    fi

    # Weights and Biases is a hard dependency of rfproteina but has nothing to log to here
    export WANDB_MODE=disabled

    # Rewrite input paths in the spec to the staged basenames
    ${projectDir}/bin/rfd4_proteina/rfd4_config.py stage ${config_spec} -o ${spec_name}

    rfd4-generate \\
        inputs=${spec_name} \\
        out_dir=rundir \\
        num_replicates=${n_replicates} \\
        batch_size=${batch_size} \\
        num_workers=${params.rfd4_num_workers} \\
        seed=${seed} \\
        hydra.run.dir=./hydra_outputs \\
        ${searchpath_arg} \\
        ${metrics_arg} \\
        ${experiment_arg} \\
        ${nsteps_arg} \\
        ${recycle_arg} \\
        ${compile_arg} \\
        ${partial_arg} \\
        ${inverse_folding_arg} \\
        ${extra_args_str} \\
        ${task.ext.args ?: ''}

    ${projectDir}/bin/rfd4_proteina/collect_rfd4_designs.py rundir \\
        --design-name "${design_name}" \\
        --batch ${batch_index} \\
        --seed ${seed} \\
        -o output \\
        --refolded-dir refolded \\
        ${gzip_paths_arg} \\
        --tsv rfd4_designs_batch${batch_index}.tsv
${gzip_cmd}
    """
}

// Compared as a string: Nextflow gives a boolean for `--flag false` but the literal string when
// the same value comes from a -params-file or a config.
boolean rfd4IsFalse(def value) {
    return value == null || value.toString().toLowerCase() in ['false', '0', '']
}

/*
Usage:

https://rfd4-proteina.org/latest/reference/cli-options.html
https://github.com/RosettaCommons/RFD4-Proteina

rfd4-generate is a Hydra application: every option is `key=value`, never `--key value`.

Key options used above:

  inputs                  Annotated CIF/BCIF, a JSON/YAML condition spec, or a directory of them
  out_dir                 Output root; designs land in <out_dir>/inference_samples/<example_id>/
  num_replicates          Designs generated per input example
  batch_size              Designs processed in parallel on the GPU
  seed                    Random seed; null (the default) means a fresh seed each run
  inference_experiment    Experiment preset composing generation, search and metrics.
                          `quickstart` skips metrics and the torch.compile warm-up.
  generation.args.nsteps  Integration steps in the sampling schedule (default 60)
  recycle_strategy        Trunk recycle schedule, e.g. thinking_medium, high/midpeak
  compile_lengths         Token buckets padded to for the compiled trunk; null runs it eagerly
  generation.args.partial_trajectory_fraction_steps
                          Partial diffusion: run only the final fraction of nsteps
  generation=inverse_folding
                          Hold the input backbone fixed and resample sequence/side chains
  hydra.searchpath        Extra config directories; configs found there are composed on top of
                          the container's own (--rfd4_metrics_config_dir)
*/
