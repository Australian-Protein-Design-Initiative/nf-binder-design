/*
FOLD_TEMPLATES: match --templates structures to the query chains (fold.nf /
fold_pulldown.nf). Emits a value channel holding the matched-templates
directory, or the empty_templates placeholder when --templates is unset, so
engine input generators can always take it as a path input.
*/

include { MATCH_FOLD_TEMPLATES } from '../../modules/local/fold/common/match_fold_templates'
include { foldParams; foldParamsNameFor } from '../../modules/local/fold/common/fold_params'

def templateFiles(spec) {
    def given = file(spec.toString())
    def files = (!(given instanceof List) && given.isDirectory()) \
        ? file("${spec}/*.{pdb,ent,cif,mmcif,pdb.gz,ent.gz,cif.gz,mmcif.gz}") \
        : given
    return (files instanceof List ? files : [files]).findAll { it.exists() }
}

workflow FOLD_TEMPLATES {
    take:
    ch_query_fastas // FASTA path(s) whose records may be templated

    main:
    // Read once into a local: on 24.04.3 a workflow body that passes bare `params` to a
    // function inside an `if` and again inside a `def` initialiser fails to compile with
    // "Variable `params` already defined in the process scope".
    // Not named `templates`: that is this workflow's emit name, and a local of the same
    // name in the body shadows it ("Missing workflow output parameter: templates").
    def templates_spec = foldParams(params, 'templates')
    def templates_flag = foldParamsNameFor(params, 'templates')
    def extra_target_struct = (templates_flag == 'refold_templates' && params.containsKey('refold_target_structure') && params.refold_target_structure) \
        ? params.refold_target_structure : null
    if (templates_spec) {
        def files = templateFiles(templates_spec)
        if (extra_target_struct) {
            def target_file = file(extra_target_struct.toString())
            if (target_file.exists()) {
                files = (files + [target_file]).unique { f -> f.toAbsolutePath().normalize() }
            }
        }
        if (!files) {
            error("--${templates_flag} ${templates_spec}: no .pdb / .cif files found")
        }
        MATCH_FOLD_TEMPLATES(files, ch_query_fastas.collect())
        ch_templates = MATCH_FOLD_TEMPLATES.out.templates
    }
    else {
        ch_templates = Channel.value(file("${projectDir}/assets/dummy_files/empty_templates"))
    }

    emit:
    templates = ch_templates
}
