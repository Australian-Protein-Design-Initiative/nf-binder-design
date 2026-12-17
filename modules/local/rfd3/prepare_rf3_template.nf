// Prepares the target structure for use as the single RF3 template:
// Resolve contigs from contigs_string (params mode) or from contigs_or_config file (config mode: JSON or plain).
// 0) Convert CIF to PDB if needed (gemmi)
// 1) Trim to contigs so the template matches what RFDiffusion3 sees (trim_to_contigs.py; supports RFD3 v3 contig syntax)
// 2) Rename all chains to target_chain (gemmi) so the template chain_id matches RFD3 output for the target polymer
process PREPARE_RF3_TEMPLATE {
    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    publishDir path: "${params.outdir}/rfd3/rf3_template", pattern: 'template_rf3.pdb', mode: 'copy'

    input:
    tuple path(structure), path(contigs_or_config), val(contigs_string), val(target_chain)

    output:
    path('template_rf3.pdb'), emit: pdb

    script:
    def esc = contigs_string?.toString()?.replace("'", "'\"'\"'") ?: ''
    """
    set -euo pipefail

    # Resolve contigs and optional requested ligands: from value (params mode) or from file (config mode)
    ligands=""
    if [[ -n '${esc}' ]]; then
        echo -n '${esc}' > contigs.txt
        contigs=\$(cat contigs.txt)
    elif [[ "${contigs_or_config}" == *.json ]]; then
        contigs=\$(python3 -c "import json; c=json.load(open('${contigs_or_config}')); v=list(c.values())[0] if c else {}; print(v.get('contig',''))")
        ligands=\$(python3 -c "import json; c=json.load(open('${contigs_or_config}')); v=list(c.values())[0] if c else {}; lig=v.get('ligand',''); print(','.join(lig) if isinstance(lig, list) else (lig or ''))")
    else
        contigs=\$(cat "${contigs_or_config}" | tr -d '\\n' | sed 's#^[[:space:]]*##;s#[[:space:]]*\$##')
    fi

    # Step 0: Convert CIF to PDB if needed (trim_to_contigs uses Biopython PDB parser)
    work="${structure}"
    if [[ "${structure}" == *.cif ]] || [[ "${structure}" == *.cif.gz ]]; then
        gemmi convert "${structure}" work.pdb
        work=work.pdb
    fi

    # Step 1: Trim to contigs (skip if no contigs so we keep full structure)
    if [[ -n "\${contigs}" ]]; then
        lig_args=()
        if [[ -n "\${ligands}" ]]; then
            lig_args=(--keep-ligands "\${ligands}")
        fi
        python3 ${projectDir}/bin/trim_to_contigs.py "\${work}" "\${contigs}" "\${lig_args[@]}" -o trimmed.pdb
    else
        cp "\${work}" trimmed.pdb
    fi

    # Step 2: Rename polymer chains to target_chain list (single or comma-separated) to match RFD3 polymer order
    chains=\$(python3 ${projectDir}/bin/rfd3/gemmi_list_chains.py trimmed.pdb || true)
    IFS=',' read -ra src_arr <<< "\$(echo \$chains | tr ' ' ',')"
    IFS=',' read -ra dst_arr <<< "${target_chain}"
    if [[ "\${#dst_arr[@]}" -le 1 ]]; then
        rename_args=""
        if [[ -n "\${ligands}" ]]; then
            # Only rename the first (polymer) chain so preserved ligand chains keep distinct IDs
            if [[ "\${#src_arr[@]}" -ge 1 && "\${src_arr[0]}" != "${target_chain}" ]]; then
                rename_args="--rename-chain=\${src_arr[0]}:${target_chain}"
            fi
        else
            for ch in \$chains; do
                if [[ "\$ch" != "${target_chain}" ]]; then
                    rename_args="\${rename_args} --rename-chain=\${ch}:${target_chain}"
                fi
            done
        fi
        if [[ -n "\${rename_args}" ]]; then
            gemmi convert trimmed.pdb template_rf3.pdb \${rename_args}
        else
            cp trimmed.pdb template_rf3.pdb
        fi
    elif [[ "\$(IFS=,; echo "\${src_arr[*]:-}")" == "\$(IFS=,; echo "\${dst_arr[*]:-}")" ]]; then
        cp trimmed.pdb template_rf3.pdb
    else
        # Collision-free two-pass rename via unused temporary chain letters
        tmp_letters=(Z Y X W V U T S R Q P O N M L K J I H G F E D C B A)
        tmp_args=""
        final_args=""
        used_tmp=()
        n=\${#dst_arr[@]}
        if [[ "\${#src_arr[@]}" -lt "\$n" ]]; then
            n=\${#src_arr[@]}
        fi
        for (( i=0; i<n; i++ )); do
            if [[ "\${src_arr[\$i]}" != "\${dst_arr[\$i]}" ]]; then
                # Pick an unused single-char temp chain ID
                tch=""
                for cand in "\${tmp_letters[@]}"; do
                    if [[ ! " \${src_arr[*]:-} \${dst_arr[*]:-} \${used_tmp[*]:-} " =~ " \${cand} " ]]; then
                        tch="\${cand}"
                        used_tmp+=("\${cand}")
                        break
                    fi
                done
                tmp_args="\${tmp_args} --rename-chain=\${src_arr[\$i]}:\${tch}"
                final_args="\${final_args} --rename-chain=\${tch}:\${dst_arr[\$i]}"
            fi
        done
        gemmi convert trimmed.pdb tmp_renamed.pdb \${tmp_args}
        gemmi convert tmp_renamed.pdb template_rf3.pdb \${final_args}
    fi
    """
}

// User-supplied RF3 template: rename/select chains to rfd3TargetChain; map template_selection
// from the user's file chain IDs to the prepared chain ID (written to rf3_template_selection_mapped.txt).
process RENAME_RF3_TEMPLATE_CHAINS {
    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    publishDir path: "${params.outdir}/rfd3/rf3_template", pattern: 'template_rf3.*', mode: 'copy'
    publishDir path: "${params.outdir}/rfd3/rf3_template", pattern: 'rf3_template_selection_mapped.txt', mode: 'copy'

    input:
    tuple path(structure), val(target_chain), val(template_selection_b64)

    output:
    path('template_rf3.*'), emit: structure
    path('rf3_template_selection_mapped.txt'), emit: selection_mapped

    script:
    def name = structure.name
    def ext = (name.endsWith('.cif') || name.endsWith('.cif.gz')) ? 'cif' : 'pdb'
    def tc = target_chain.toString()
    def b64 = template_selection_b64.toString()
    """
    set -euo pipefail
    echo '${b64}' | base64 -d > rf3_tsel_user.txt
    python3 ${projectDir}/bin/rfd3/prepare_rf3_user_template.py \\
        --structure "${structure}" \\
        --target-chain '${tc}' \\
        --template-selection-file rf3_tsel_user.txt \\
        -o template_rf3.${ext} \\
        --write-mapped-selection rf3_template_selection_mapped.txt
    """
}
