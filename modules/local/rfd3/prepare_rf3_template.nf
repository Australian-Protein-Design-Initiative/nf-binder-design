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

    # Step 2: Rename polymer chains (in contig order) to target_chain list while keeping
    # non-polymer ligand chains separate and collision-free.
    all_chains=\$(python3 ${projectDir}/bin/rfd3/gemmi_list_chains.py trimmed.pdb || true)
    chains=\$(python3 ${projectDir}/bin/rfd3/gemmi_list_chains.py trimmed.pdb --polymers-only --contigs "\${contigs}" || true)
    IFS=',' read -ra all_arr <<< "\$(echo \$all_chains | tr ' ' ',')"
    IFS=',' read -ra src_arr <<< "\$(echo \$chains | tr ' ' ',')"
    IFS=',' read -ra dst_arr <<< "${target_chain}"
    extra_arr=()
    for ch in "\${all_arr[@]:-}"; do
        [[ -z "\${ch}" ]] && continue
        is_poly=0
        for pch in "\${src_arr[@]:-}"; do
            if [[ "\${ch}" == "\${pch}" ]]; then
                is_poly=1
                break
            fi
        done
        if [[ "\${is_poly}" -eq 0 ]]; then
            extra_arr+=("\${ch}")
        fi
    done

    tmp_letters=(Z Y X W V U T S R Q P O N M L K J I H G F E D C B A)
    used_extra=()
    tmp_args=""
    final_args=""
    used_tmp=()

    for ex in "\${extra_arr[@]:-}"; do
        [[ -z "\${ex}" ]] && continue
        collides=0
        for dch in "\${dst_arr[@]:-}"; do
            if [[ "\${ex}" == "\${dch}" ]]; then
                collides=1
                break
            fi
        done
        if [[ "\${collides}" -eq 1 ]]; then
            lch=""
            for cand in "\${tmp_letters[@]}"; do
                if [[ ! " \${all_arr[*]:-} \${dst_arr[*]:-} \${used_extra[*]:-} \${used_tmp[*]:-} " =~ " \${cand} " ]]; then
                    lch="\${cand}"
                    used_extra+=("\${cand}")
                    break
                fi
            done
            if [[ -z "\${lch}" ]]; then
                echo "ERROR: no unused chain ID left to relocate non-polymer chain \${ex}" >&2
                exit 1
            fi
            tmp_args="\${tmp_args} --rename-chain=\${ex}:\${lch}"
        fi
    done

    if [[ "\${#dst_arr[@]}" -le 1 ]]; then
        dst="\${dst_arr[0]:-}"
        if [[ -n "\${dst}" ]]; then
            for pch in "\${src_arr[@]:-}"; do
                [[ -z "\${pch}" ]] && continue
                if [[ "\${pch}" != "\${dst}" ]]; then
                    tch=""
                    for cand in "\${tmp_letters[@]}"; do
                        if [[ ! " \${all_arr[*]:-} \${dst_arr[*]:-} \${used_extra[*]:-} \${used_tmp[*]:-} " =~ " \${cand} " ]]; then
                            tch="\${cand}"
                            used_tmp+=("\${cand}")
                            break
                        fi
                    done
                    if [[ -z "\${tch}" ]]; then
                        echo "ERROR: no unused temporary chain ID left for \${pch}" >&2
                        exit 1
                    fi
                    tmp_args="\${tmp_args} --rename-chain=\${pch}:\${tch}"
                    final_args="\${final_args} --rename-chain=\${tch}:\${dst}"
                fi
            done
        fi
    else
        n=\${#dst_arr[@]}
        if [[ "\${#src_arr[@]}" -lt "\$n" ]]; then
            n=\${#src_arr[@]}
        fi
        for (( i=0; i<n; i++ )); do
            if [[ "\${src_arr[\$i]}" != "\${dst_arr[\$i]}" ]]; then
                tch=""
                for cand in "\${tmp_letters[@]}"; do
                    if [[ ! " \${all_arr[*]:-} \${dst_arr[*]:-} \${used_extra[*]:-} \${used_tmp[*]:-} " =~ " \${cand} " ]]; then
                        tch="\${cand}"
                        used_tmp+=("\${cand}")
                        break
                    fi
                done
                if [[ -z "\${tch}" ]]; then
                    echo "ERROR: no unused temporary chain ID left for \${src_arr[\$i]}" >&2
                    exit 1
                fi
                tmp_args="\${tmp_args} --rename-chain=\${src_arr[\$i]}:\${tch}"
                final_args="\${final_args} --rename-chain=\${tch}:\${dst_arr[\$i]}"
            fi
        done
    fi

    if [[ -n "\${tmp_args}" ]]; then
        gemmi convert trimmed.pdb tmp_renamed.pdb \${tmp_args}
        if [[ -n "\${final_args}" ]]; then
            gemmi convert tmp_renamed.pdb template_rf3.pdb \${final_args}
        else
            cp tmp_renamed.pdb template_rf3.pdb
        fi
    else
        cp trimmed.pdb template_rf3.pdb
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
