// Stack the fold score tables of a run that used both refold paths.
//
// A single --method inverse_fold run can hold binder-mode inputs (2 chains, one
// designed - folded by FOLD_PULLDOWN_CORE into fold_pulldown_scores.tsv) and
// whole-structure-mode inputs (monomers, all-designable, or 3+ chains - folded by
// FOLD into fold_scores.tsv). The two tables do not share a header: only the
// pulldown one carries pair_id/target/binder.
//
// REFOLD_SAMPLE_SCORES takes one table, so without this the mix() of the two
// channels would run it (and INVERSE_FOLD_COMBINE_SCORES) once per table and
// publish half the designs under the same filename. Stacking on the union of
// columns keeps one row per sample across both modes;
// bin/refold/sample_scores.py reads the design id from `binder` when it is set
// and falls back to `id`, which is exactly what the empty cells concat_tables.py
// writes for the whole-structure rows give it.
process INVERSE_FOLD_FOLD_SCORES {
    tag "fold_scores_all"

    container 'ghcr.io/australian-protein-design-initiative/containers/nf-binder-design-utils:0.1.8'

    input:
    path tables, stageAs: 'fold_tables/*'

    output:
    path 'fold_scores_all.tsv', emit: scores

    script:
    """
    set -euo pipefail

    python3 ${projectDir}/bin/concat_tables.py \\
        --sort-by id \\
        fold_tables/*.tsv \\
        -o fold_scores_all.tsv
    """
}
