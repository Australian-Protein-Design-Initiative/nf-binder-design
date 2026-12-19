/*
Parameter lookup for the fold stack's flags.

The fold stack doubles as the refolding stack for binder-design workflows, so every
one of its flags is, in a design workflow, a knob on the refold at the end of the
pipeline. Those workflows therefore declare each one refold_-prefixed and nothing
else (conf/refold_fold_stack.config), while --method fold and --method fold_pulldown
declare the plain names with their own values. One rule covers both: where a refold_
copy is declared, that is the only name read; where none is, the plain name is.

Deciding by "is it declared" rather than "is it set" is what keeps a design-time flag
out of the refold. Some design workflows give a plain name a different meaning -
rfd3's --rf3_batch_size is MPNN designs per RF3 task, not samples per fold job - so a
fallback to the plain name would leak that value into the refold.

This is also why the refold's copies cannot move to conf/refold.config, which every
entrypoint includes: --method fold would then read them instead of its own.
*/

// The name in effect: the refold_ copy wherever it is declared, otherwise the plain one.
def foldParamsNameFor(Map params, String param) {
    def prefixed = "refold_${param}".toString()
    return params.containsKey(prefixed) ? prefixed : param
}

// A fold-stack flag's value, or null when neither name is declared.
def foldParams(Map params, String param) {
    def key = foldParamsNameFor(params, param)
    if (param == 'templates' && key == 'refold_templates' && !params[key] && params.containsKey('refold_target_structure') && params['refold_target_structure']) {
        return params['refold_target_structure']
    }
    return params.containsKey(key) ? params[key] : null
}
