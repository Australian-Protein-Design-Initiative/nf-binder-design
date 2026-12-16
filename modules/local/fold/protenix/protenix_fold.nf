// Protenix (AF3-style) folding process for fold.nf's 4th --methods engine
// (see plans/fold-nf-multi-method-folding.md Phase 3). Weights are baked into
// the container under $PROTENIX_ROOT_DIR (/weights/protenix: checkpoint/ and
// common/), so `protenix pred` needs no download at predict time. The image is
// built from upstream commit 85767b8, which includes the JSON template support
// (c5b7446) that --templates needs.
include { foldNamingFlatSubdir; foldNamingFlatPrefix; foldNamingIsModelStructure; foldNamingProtenixSeedBit } from '../common/fold_naming'
include { foldParams } from '../common/fold_params'

process PROTENIX_FOLD {
    label 'gpu'

    tag "${meta.id}${meta.fold_batch ? " batch${meta.fold_batch}" : ''}${meta.msa_depth_tag ? " msa${meta.msa_depth_tag}" : ''}"

    container 'ghcr.io/australian-protein-design-initiative/containers/protenix:2026-09-21_85767b8_weights'

    // Recursive glob publish - see modules/local/fold/rf3/rf3_fold.nf's comment for
    // why (publishDir pattern/saveAs only see the top-level output *item*,
    // never files nested inside it). protenix pred writes to
    // out_dir/<name>/seed_<seed>/predictions/... where name == meta.id (see
    // generate_protenix_input.nf's --name '${meta.id}'; confirmed against
    // runner/inference.py's infer_predict(), which uses each JSON job's
    // top-level "name" field as both dump dataset dir and sample_name), so
    // strip only the task-local "output/" prefix to land at
    // <outdir>/fold/protenix/<meta.id>/... . When fold.nf splits --n_predictions
    // across jobs, nest under batch_N/ so sample indices do not collide (seed
    // dirs alone are not enough when seeds are unset and collide).
    publishDir(
        path: "${params.outdir}/${params.fold_publish_dir ?: 'fold'}/protenix",
        mode: 'copy',
        saveAs: { filename ->
            def rel = filename.toString().replaceFirst(/^output\//, '')
            if (meta.fold_namespaced && rel.startsWith("${meta.id}/")) {
                def tail = rel.substring(meta.id.toString().length() + 1)
                def msa_bit = meta.msa_depth_tag ? "_msa_${meta.msa_depth_tag}" : ''
                return "${meta.id}/batch_${meta.fold_batch}${msa_bit}/${tail}"
            }
            return rel
        }
    )
    // Second publishDir: gather the per-sample mmCIF predictions into the shared
    // flat <outdir>/fold/predictions/ dir with a protenix_ prefix.
    publishDir(
        path: "${params.outdir}/${params.fold_publish_dir ?: 'fold'}/predictions",
        mode: 'copy',
        saveAs: { filename ->
            def bn = filename.toString().replaceFirst(/^.*\//, '')
            if (!foldNamingIsModelStructure('protenix', bn)) { return null }
            // The seed goes back into the name here: Protenix keeps its seeds apart by
            // directory only, so a multi-seed job's samples all share a basename.
            return "${foldNamingFlatSubdir(meta)}${foldNamingFlatPrefix('protenix', meta)}${foldNamingProtenixSeedBit(filename)}${bn}"
        }
    )
    // Sequence IDs used in each MSA depth job (when --msa_subsample is on).
    publishDir(
        path: "${params.outdir}/${params.fold_publish_dir ?: 'fold'}/msa_ids",
        mode: 'copy',
        pattern: '*_ids.txt'
    )

    input:
    tuple val(meta), path(fasta), path(a3m), path(protenix_input_json), path(protenix_templates)

    output:
    tuple val(meta), path('output/**'), emit: predictions
    path("*_ids.txt"), emit: msa_ids, optional: true
    tuple val(meta), path('output/**/*_summary_confidence_sample_*.json'), emit: confidence_json

    script:
    // Per-job sample count from fold fan-out meta, else --protenix_batch_size /
    // default 5 when neither n_predictions nor batch size set a meta override.
    def sample = meta.fold_batch_size ?: (foldParams(params, 'protenix_batch_size') ?: 5)
    // Seed from meta when fold fans a pinned --protenix_seeds across batches;
    // else params; unset -> omit (protenix default, -resume-stable).
    def seeds = meta.protenix_seeds != null ? meta.protenix_seeds : foldParams(params, 'protenix_seeds')
    def seeds_arg = seeds ? "--seeds ${seeds}" : ''
    def do_subsample = meta.msa_max_seq != null
    def write_msa_ids = meta.msa_depth_tag != null
    def batch_bit = meta.fold_namespaced ? "batch${meta.fold_batch}_" : ''
    def msa_ids_file = write_msa_ids \
        ? "protenix_${batch_bit}msa${meta.msa_depth_tag}_${meta.id}_ids.txt" \
        : ''
    """
    set -euo pipefail

    # Optional CF-random-style MSA subsample (JSON uses a3m basename)
    if [[ "${do_subsample}" == "true" ]]; then
        python3 ${projectDir}/bin/fold/subsample_a3m.py \
            --a3m "${a3m}" \
            --max-seq ${meta.msa_max_seq} \
            --max-extra-seq ${meta.msa_max_extra_seq} \
            --seed ${meta.msa_subsample_seed} \
            -o subsampled.a3m \
            --ids-output "${msa_ids_file}"
        rm -f "${a3m}"
        mv subsampled.a3m "${a3m}"
    elif [[ "${write_msa_ids}" == "true" ]]; then
        python3 ${projectDir}/bin/fold/subsample_a3m.py \
            --a3m "${a3m}" \
            --ids-only \
            --ids-output "${msa_ids_file}"
    fi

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

    mkdir -p output

    # JSON templates (--templates) need --use_template; chains without a
    # templatesPath fold template-free.
    use_template=false
    if compgen -G "${protenix_templates}/*.json" >/dev/null; then
        use_template=true
        # Template mode creates mmcif/ (and caches) under PROTENIX_ROOT_DIR, which
        # is read-only in the image, so give it a task-local root linking the
        # image's checkpoints and data.
        mkdir -p protenix_root/mmcif
        for d in "\${PROTENIX_ROOT_DIR}"/*; do
            ln -sfn "\${d}" "protenix_root/\$(basename "\${d}")"
        done
        export PROTENIX_ROOT_DIR="\${PWD}/protenix_root"
    fi

    protenix pred \\
        --input ${protenix_input_json} \\
        --out_dir output \\
        ${seeds_arg} \\
        --cycle ${foldParams(params, 'protenix_cycle')} \\
        --step ${foldParams(params, 'protenix_step')} \\
        --sample ${sample} \\
        --model_name ${foldParams(params, 'protenix_model_name')} \\
        --use_msa ${foldParams(params, 'protenix_use_msa')} \\
        --need_atom_confidence ${foldParams(params, 'protenix_need_atom_confidence')} \\
        --use_template \${use_template} \\
        ${task.ext.args ?: ''}
    """
}
