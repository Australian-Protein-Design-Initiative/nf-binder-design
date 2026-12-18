include { foldParams } from '../common/fold_params'
include { foldSpecRoleArgs } from '../common/fold_spec_entities'

// Chai-1 entity FASTA and covalent-bond restraints for a folding spec.
//
// Runs in nf-binder-design-utils rather than the Chai-1 image: converting a CCD
// ligand to the SMILES string `>ligand|` wants needs biotite's component
// dictionary and rdkit, neither of which is in the Chai-1 image. CHAI1 stages
// what this writes and hands it straight to chai_lab.
//
// Emits the pair FASTA unchanged alongside the generated files, so CHAI1 keeps
// using it for MSA and template matching: the spec only adds entities and
// modified-residue codes, it does not change which protein sequences are folded.
process GENERATE_CHAI1_INPUT {
    tag "${meta.id}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.11'

    publishDir path: { "${params.outdir}/${params.fold_publish_dir ?: 'fold'}/chai1/${meta.id}" }, mode: 'copy', pattern: 'chai_dropped_chains.txt'

    input:
    tuple val(meta), path(fasta), path(a3ms)
    path spec

    output:
    tuple val(meta), path(fasta), path(a3ms), path('chai_input.fasta'), path('chai_bonds.restraints'), path('chai_ligand_names.json'), emit: with_entities
    path('chai_dropped_chains.txt'), emit: dropped

    script:
    def drop_unsupported = foldParams(params, 'drop_unsupported_entities') ? 'drop' : 'error'
    def role_args = foldSpecRoleArgs(meta)
    def spec_arg = spec.name == 'no_fold_spec.json' \
        ? '' \
        : "--spec '${spec}' --on-unsupported '${drop_unsupported}' ${role_args}".trim()
    """
    set -euo pipefail

    python ${projectDir}/bin/fold/make_chai1_input.py \\
        --fasta ${fasta} \\
        ${spec_arg} \\
        -o chai_input.fasta \\
        --restraints-output chai_bonds.restraints \\
        --dropped-output chai_dropped_chains.txt \\
        --ligand-names-output chai_ligand_names.json

    # run_chai1.py treats both as optional, but Nextflow needs every declared output
    # to exist whether or not the spec held bonds or CCD ligands.
    touch chai_bonds.restraints chai_ligand_names.json chai_dropped_chains.txt
    """
}
