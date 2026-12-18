// The whole designed assembly as an AlphaFold3 input JSON: every polymer chain, every
// non-polymer entity (glycans, ligands, ions) and the covalent bonds between them.
//
// This is what the refold's FASTA cannot say. A FASTA carries protein sequences, so a
// target's N-glycans and the Asn-NAG bonds holding them on are simply absent from it,
// and an engine that could fold them never gets the chance. The spec is the artifact
// that closes that gap - see plans/folding-spec-tool.md.
//
// One design is enough: the non-polymer entities and the bonds belong to the target,
// which every design shares. Only the binder sequence differs, and it has no glycans.
//
// --bonds-from matters more than it looks. RFD4-Proteina's design mmCIF declares the
// intra-glycan bonds but not the three Asn-NAG bonds that attach them, and diffusion
// moves the sugars 2.6 to 4.4 A off their attachment point, so geometry cannot recover
// them either: a 2.0 A cutoff finds none of the three and a 4.5 A cutoff would invent
// bonds on any other structure. The input structure declares all of them correctly, so
// the topology is inherited from there and mapped onto the design's residues.
// --method fold uses this too, against the structure it was handed rather than a design,
// so the publish location and the file prefix are inputs: 'refold' keeps the refold's
// published names, 'fold' gives fold/input/fold_spec.json.
process REFOLD_SPEC {
    tag "${prefix}_spec"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.11'

    // A closure, not a plain string: a publishDir interpolating one of the process's own
    // inputs fails on Nextflow 26 before any task runs when written as a string.
    publishDir path: { "${params.outdir}/${publish_dir}/input" }, mode: 'copy'

    input:
    path design
    // The structure the designs were built from, whose _struct_conn is trusted over the
    // design's own. The empty placeholder means "take the design's bonds as they are".
    path bonds_from
    val publish_dir
    val prefix
    val strip_binder_chains
    val on_unsupported

    output:
    path "${prefix}_spec.json", emit: spec
    path "${prefix}_spec_bonds.json", emit: bond_report
    path "${prefix}_spec_drops.json", emit: drop_report
    path "${prefix}_spec_bond_check.json", emit: bond_check
    path "${prefix}_spec_chain_map.json", emit: chain_map

    script:
    def has_bonds_src = bonds_from.name != 'no_refold_bonds.cif'
    def strip_arg = strip_binder_chains ? "--strip-binder-chemistry '${strip_binder_chains}' --chain-map ${prefix}_spec_chain_map.json" : ''
    // fail, not warn-drop: an engine-specific drop here would put the silent degradation
    // back in, one layer down. af3 is the output dialect because it is the only one that
    // expresses multi-CCD entities and bonds together; converting to an engine's own
    // dialect is where a capability gate belongs.
    """
    set -euo pipefail

    python3 ${projectDir}/bin/refold/normalize_spec_cif.py '${design}' _spec_input.cif --chain-map-out ${prefix}_spec_chain_map.json

    bonds_args=()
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

    # A bond carries a residue position and an atom name, and nothing in the file makes
    # them agree. An off-by-N in the numbering gives a spec that parses, converts and
    # folds - against the wrong residue. Asparagine has an ND2 and arginine does not, so
    # the component dictionary settles it.
    python ${projectDir}/bin/refold/check_spec_bonds.py ${prefix}_spec.json \\
        ${strip_arg} \\
        --on-unsupported ${on_unsupported} \\
        --report ${prefix}_spec_bond_check.json
    """
}
