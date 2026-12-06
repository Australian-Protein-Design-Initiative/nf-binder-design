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
process REFOLD_SPEC {
    tag "refold_spec"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.11'

    publishDir path: "${params.outdir}/${params.refold_publish_dir ?: 'refold'}/input", mode: 'copy'

    input:
    path design
    // The structure the designs were built from, whose _struct_conn is trusted over the
    // design's own. The empty placeholder means "take the design's bonds as they are".
    path bonds_from

    output:
    path 'refold_spec.json', emit: spec
    path 'refold_spec_bonds.json', emit: bond_report
    path 'refold_spec_drops.json', emit: drop_report
    path 'refold_spec_bond_check.json', emit: bond_check

    script:
    def bonds_arg = bonds_from.name == 'no_refold_bonds.cif' ? '' : "--bonds-from '${bonds_from}'"
    // fail, not warn-drop: an engine-specific drop here would put the silent degradation
    // back in, one layer down. af3 is the output dialect because it is the only one that
    // expresses multi-CCD entities and bonds together; converting to an engine's own
    // dialect is where a capability gate belongs.
    """
    set -euo pipefail

    # Some design engines (e.g. RosettaFold3 / atomworks) write minimal mmCIFs
    # without _entity or _entity_poly; gemmi convert reconstructs them for pxm.
    spec_input='${design}'
    if ! grep -q '^_entity_poly\\.' '${design}'; then
        gemmi convert '${design}' _refold_spec_input.cif
        spec_input='_refold_spec_input.cif'
    fi

    pxm gen-input \\
        -i "\${spec_input}" \\
        -it cif \\
        -ot af3 \\
        -ns 1 \\
        --keep_polymer_crosslinks \\
        --on-unsupported fail \\
        ${bonds_arg} \\
        --report refold_spec_bonds.json \\
        --drop-report refold_spec_drops.json \\
        -o refold_spec.json

    # A bond carries a residue position and an atom name, and nothing in the file makes
    # them agree. An off-by-N in the numbering gives a spec that parses, converts and
    # folds - against the wrong residue. Asparagine has an ND2 and arginine does not, so
    # the component dictionary settles it.
    python ${projectDir}/bin/refold/check_spec_bonds.py refold_spec.json \\
        --report refold_spec_bond_check.json
    """
}
