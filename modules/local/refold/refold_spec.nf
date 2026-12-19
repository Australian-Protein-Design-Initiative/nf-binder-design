// The whole target/designed assembly as an AlphaFold3 input JSON: every polymer chain,
// every non-polymer entity (glycans, ligands, ions) and the covalent bonds between them.
//
// target_source_mode selects the spec source:
//   - 'original_target': restrict bonds_from (original mmCIF) to the design's target
//                        assembly via extract_target_spec_cif.py (recovers entities
//                        lost upstream, preserves crops and excludes unrelated chains).
//   - 'replacement':     use design (a replacement target-only mmCIF) directly, with
//                        no bond inheritance and no binder stripping.
//   - 'design':          use design directly (fold, fold_pulldown, or REFOLD with no
//                        original mmCIF), inheriting _struct_conn from bonds_from when
//                        provided and checking/stripping binder chemistry when requested.
process REFOLD_SPEC {
    tag "${prefix}_spec"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.11'

    publishDir path: { "${params.outdir}/${publish_dir}/input" }, mode: 'copy'

    input:
    path design
    path bonds_from, stageAs: 'bonds_from/*'
    val publish_dir
    val prefix
    val strip_binder_chains
    val on_unsupported
    val target_chains_csv
    val target_source_mode

    output:
    path "${prefix}_spec.json", emit: spec
    path "${prefix}_spec_bonds.json", emit: bond_report
    path "${prefix}_spec_drops.json", emit: drop_report
    path "${prefix}_spec_bond_check.json", emit: bond_check
    path "${prefix}_spec_chain_map.json", emit: chain_map
    path "${prefix}_spec_source.json", emit: source_report

    script:
    def has_bonds_src = bonds_from.name != 'no_refold_bonds.cif'
    def mode = target_source_mode ?: 'design'
    def strip_arg = (mode == 'design' && strip_binder_chains) \
        ? "--strip-binder-chemistry '${strip_binder_chains}' --chain-map ${prefix}_spec_chain_map.json" \
        : ''
    """
    set -euo pipefail

    bonds_args=()
    if [[ "${mode}" == "original_target" ]]; then
        python3 ${projectDir}/bin/refold/extract_target_spec_cif.py \\
            --original '${bonds_from}' \\
            --design '${design}' \\
            --target-chains '${target_chains_csv}' \\
            --binder-chains '${strip_binder_chains}' \\
            -o _target_extracted.cif \\
            --source-report ${prefix}_spec_source.json
        python3 ${projectDir}/bin/refold/normalize_spec_cif.py _target_extracted.cif _spec_input.cif --chain-map-out ${prefix}_spec_chain_map.json
    elif [[ "${mode}" == "replacement" ]]; then
        python3 ${projectDir}/bin/refold/normalize_spec_cif.py '${design}' _spec_input.cif --chain-map-out ${prefix}_spec_chain_map.json
        python3 -c 'import json, sys; open(sys.argv[1], "w").write(json.dumps({"target_source": "replacement", "source_file": sys.argv[2]}, indent=2) + "\\n")' ${prefix}_spec_source.json '${design}'
    else
        python3 ${projectDir}/bin/refold/normalize_spec_cif.py '${design}' _spec_input.cif --chain-map-out ${prefix}_spec_chain_map.json
        python3 -c 'import json, sys; open(sys.argv[1], "w").write(json.dumps({"target_source": "design", "source_file": sys.argv[2]}, indent=2) + "\\n")' ${prefix}_spec_source.json '${design}'
        if [[ "${has_bonds_src}" == "true" ]]; then
            bf_lower=\$(echo '${bonds_from}' | tr '[:upper:]' '[:lower:]')
            case "\${bf_lower}" in
                *.cif|*.mmcif|*.cif.gz|*.mmcif.gz)
                    python3 ${projectDir}/bin/refold/normalize_spec_cif.py '${bonds_from}' _bonds_from.cif
                    bonds_args=(--bonds-from _bonds_from.cif)
                    ;;
                *)
                    echo "WARNING: skipping --bonds-from '${bonds_from}' (not mmCIF; no _struct_conn table)" >&2
                    ;;
            esac
        fi
    fi

    pxm gen-input \\
        -i _spec_input.cif \\
        -it cif \\
        -ot af3 \\
        -ns 1 \\
        --keep_polymer_crosslinks \\
        --on-unsupported fail \\
        "\${bonds_args[@]}" \\
        --report ${prefix}_spec_bonds.json \\
        --drop-report ${prefix}_spec_drops.json \\
        -o ${prefix}_spec.json

    python ${projectDir}/bin/refold/check_spec_bonds.py ${prefix}_spec.json \\
        ${strip_arg} \\
        --on-unsupported ${on_unsupported} \\
        --report ${prefix}_spec_bond_check.json
    """
}
