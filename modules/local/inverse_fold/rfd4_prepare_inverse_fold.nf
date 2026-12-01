// Stages one input structure for RFD4-Proteina inverse folding: RFD4-Proteina reads
// only .cif/.cif.gz/.bcif, so a PDB is converted first, and the condition spec that
// names the designed chains is built against the converted file.
process RFD4_PREPARE_INVERSE_FOLD {
    tag "${meta.id}/${meta.variant}"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    publishDir path: { "${params.outdir}/${meta.publish_subdir}/config" }, pattern: '*_rfd4_if.json', mode: 'copy'

    input:
    tuple val(meta), path(structure)

    output:
    tuple val(meta), path('prepared/*'), path("${meta.id}_rfd4_if.json"), emit: spec

    script:
    def chains_arg = meta.design_chains ? "--design-chains '${meta.design_chains}'" : ''
    def cys_arg = (meta.omit_cys == true) ? '--omit-cys' : ''
    """
    set -euo pipefail

    mkdir -p prepared
    name="\$(basename "${structure}")"

    case "\${name}" in
        *.cif|*.cif.gz|*.bcif)
            cp "${structure}" "prepared/\${name}"
            ;;
        *)
            # Strip .gz before the format suffix, so foo.pdb.gz becomes foo.cif rather than foo.pdb.cif
            stem="\${name%.gz}"
            stem="\${stem%.*}"
            ${projectDir}/bin/rfd4_proteina/pdb_to_rfd4_cif.py "${structure}" -o "prepared/\${stem}.cif"
            ;;
    esac

    ${projectDir}/bin/rfd4_proteina/rfd4_config.py inverse-fold-spec \\
        --design-name '${meta.id}' \\
        --input "\$(ls prepared/*)" \\
        ${chains_arg} \\
        ${cys_arg} \\
        -o '${meta.id}_rfd4_if.json'
    """
}
