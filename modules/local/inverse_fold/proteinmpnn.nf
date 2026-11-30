process PROTEINMPNN {
    tag "${meta.id}/${meta.variant}"

    container 'ghcr.io/australian-protein-design-initiative/containers/kuhlman-lab-proteinmpnn:2026-02-12_f24cc02_nv-cuda12_weights'

    // outs/ is the upstream runner's own output folder name; saveAs drops it so the
    // published variant directory holds the sequences directly.
    publishDir path: { "${params.outdir}/${meta.publish_subdir}" }, pattern: 'outs/*.{fasta,npz,png,csv}', mode: 'copy', saveAs: { file(it).name }
    publishDir path: { "${params.outdir}/${meta.publish_subdir}/config" }, pattern: '*_res_specs.json', mode: 'copy'

    input:
    tuple(
        val(meta),
        path(pdb),
        path(external_weights, stageAs: 'ext_weights/*'),
        path(res_specs_json, stageAs: 'res_specs_in/*'),
        path(json_flags, stageAs: 'json_flags_in/*'),
        path(mpnn_flags, stageAs: 'mpnn_flags_in/*'),
        path(bias_aa_dict, stageAs: 'bias_aa_in/*'),
        path(bias_by_res_dict, stageAs: 'bias_by_res_in/*'),
        val(json_args),
        val(mpnn_args),
        val(design_chains),
        val(probs_cmap),
    )

    output:
    tuple val(meta), path('outs/*.fasta'), path('*_res_specs.json'), emit: designed
    tuple val(meta), path('outs/*'), emit: raw
    tuple val(meta), path('outs/*.npz'), emit: probs, optional: true
    tuple val(meta), path('outs/*.png'), emit: probs_png, optional: true
    tuple val(meta), path('outs/*.csv'), emit: af2_csv, optional: true

    script:
    // stageAs: 'dir/*' makes TaskPath.name include the subdirectory prefix ('dir/empty'),
    // so check the trailing basename rather than bare `.name != 'empty'`.
    def has_res_specs = !res_specs_json.toString().endsWith('/empty') && res_specs_json.toString() != 'empty'
    def has_json_flags = !json_flags.toString().endsWith('/empty') && json_flags.toString() != 'empty'
    def has_mpnn_flags = !mpnn_flags.toString().endsWith('/empty') && mpnn_flags.toString() != 'empty'
    def has_bias_aa = !bias_aa_dict.toString().endsWith('/empty') && bias_aa_dict.toString() != 'empty'
    def has_bias_by_res = !bias_by_res_dict.toString().endsWith('/empty') && bias_by_res_dict.toString() != 'empty'
    def has_ext_weights = !external_weights.toString().endsWith('/empty') && external_weights.toString() != 'empty'

    def json_flags_arg = has_json_flags ? "@${json_flags}" : ''
    def mpnn_flags_arg = has_mpnn_flags ? "@${mpnn_flags}" : ''
    def bias_aa_arg = has_bias_aa ? "--bias_AA_dict '${bias_aa_dict}'" : ''
    def bias_by_res_arg = has_bias_by_res ? "--bias_by_res_dict '${bias_by_res_dict}'" : ''
    def shadow_install = meta.shadow_install == true
    def cmap = probs_cmap ?: 'Reds'
    """
    set -euo pipefail

    mkdir -p input outs

    # Stage as <meta.id>.pdb (decompressing .pdb.gz) because generate_json.py
    # filters pdb_dir on file[-3:] == 'pdb' and names outputs after the stem.
    if [[ "${pdb}" == *.gz ]]; then
        gzip -dc "${pdb}" > "input/${meta.id}.pdb"
    else
        cp "${pdb}" "input/${meta.id}.pdb"
    fi

    if [[ "${has_res_specs}" == "true" ]]; then
        cp "${res_specs_json}" "${meta.id}_res_specs.json"
    else
        DESIGN_RES_ARGS=()
        if [[ -n "${design_chains}" ]]; then
            DESIGNABLE_RES=\$(python3 "${projectDir}/bin/inverse_fold/chain_residue_ranges.py" \\
                "input/${meta.id}.pdb" \\
                --chains "${design_chains}")
            DESIGN_RES_ARGS=(--designable_res "\${DESIGNABLE_RES}")
        fi

        generate_json.py \\
            ${json_flags_arg} \\
            --pdb_dir input \\
            ${json_args} \\
            "\${DESIGN_RES_ARGS[@]}" \\
            --out_path "${meta.id}_res_specs.json"
    fi

    if [[ "${shadow_install}" == "true" ]]; then
        mkdir -p mpnn_run/model_weights
        cp -r /app/proteinmpnn/run/*.py /app/proteinmpnn/run/protein_mpnn /app/proteinmpnn/run/helper_scripts mpnn_run/
        ln -s /weights/ProteinMPNN/*.pt mpnn_run/model_weights/
        if [[ "${has_ext_weights}" == "true" ]]; then
            CKPT_TARGET="\$(realpath "${external_weights}")"
        else
            CKPT_TARGET="\$(realpath "${meta.checkpoint}")"
        fi
        ln -sf "\${CKPT_TARGET}" "mpnn_run/model_weights/${meta.model_name}.pt"

        python mpnn_run/run_protein_mpnn.py \\
            ${mpnn_flags_arg} \\
            --pdb_dir input \\
            --design_specs_json "${meta.id}_res_specs.json" \\
            --out_folder outs \\
            --model_name "${meta.model_name}" \\
            ${bias_aa_arg} \\
            ${bias_by_res_arg} \\
            ${mpnn_args} \\
            ${task.ext.args ?: ''}
    else
        run_protein_mpnn.py \\
            ${mpnn_flags_arg} \\
            --pdb_dir input \\
            --design_specs_json "${meta.id}_res_specs.json" \\
            --out_folder outs \\
            --model_name "${meta.model_name}" \\
            ${bias_aa_arg} \\
            ${bias_by_res_arg} \\
            ${mpnn_args} \\
            ${task.ext.args ?: ''}
    fi

    if [[ -f "outs/${meta.id}.npz" ]]; then
        export MPLCONFIGDIR="\${PWD}/.matplotlib"
        export MPLBACKEND=Agg
        mkdir -p "\${MPLCONFIGDIR}"
        python /app/proteinmpnn/run/helper_scripts/other_tools/view_probs.py \\
            -input "outs/${meta.id}.npz" \\
            -cmap "${cmap}"
    fi
    """
}
