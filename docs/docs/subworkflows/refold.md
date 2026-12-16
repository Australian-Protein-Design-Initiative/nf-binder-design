# Refold Scoring (`--refold_with`)

Refolding provides independent structural validation for designs previously predicted
during generation.

Every design workflow evaluates its generated backbones before this stage: AlphaFold2
initial guess in `--method rfd` and `--method rfd_partial`, RosettaFold3 in
`--method rfd3`, and native AF2 prediction passes in BindCraft and Germinal. Refolding
does not replace those initial evaluations. Instead, it takes selected designs,
co-folds each binder sequence against the target using independent prediction engines,
compares predicted conformations to the designed pose, and re-scores the interface.
Initial prediction scores determine which candidates are selected for refolding.

Refold scoring is available across six design workflows: `rfd`, `rfd_partial`,
`rfd3`, `rfd4_proteina`, `bindcraft`, and `germinal`. Each workflow accepts the
same `--refold_*` parameters and appends engine-prefixed score columns to its
`combined_scores.tsv`.

Refolding is disabled by default because it requires additional GPU compute per
candidate design.

The subworkflow is implemented in `subworkflows/local/refold.nf` and
`subworkflows/local/refold_select.nf`, with shared defaults defined in
`conf/refold.config` and `conf/refold_fold_stack.config`.

## Prediction engines

Specify engines as a comma-separated list:

```bash
--refold_with boltz,chai1,openfold3
```

All engines supported by `--method fold` are available: `af2`, `af2_mono`, `boltz`,
`rf3`, `protenix`, `af3`, `openfold3`, `chai1`, `esmfold2`, and `esmfold2_fast`.

## Candidate selection

Three parameters govern candidate selection and can be combined. When none are set,
all designs are refolded:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--refold_filter` | none | Threshold filter applied to initial scores, semicolon-separated (e.g. `'ipsae>=0.5;pae_interaction<=10'`). Uses the same syntax as `--rfd_filters`. |
| `--refold_sort_by` | none | Metric used to rank candidates passing the filter; prefix with `-` for descending order. |
| `--refold_max` | none | Maximum number of designs to refold. |

Filtering and batching behaviour:

- Streaming evaluation with `--refold_filter`: filters evaluate per design. A candidate
  is submitted for refolding as soon as its initial scores are available, without waiting
  for the remaining set.
- Global evaluation with `--refold_max`: capping the number of refolded designs requires
  evaluating the full candidate set before dispatching refold jobs, because ranking
  requires global comparison.
- Ranking with `--refold_max` and `--refold_sort_by`: the pipeline selects the top N
  designs according to the specified metric. If `--refold_max` is specified without
  `--refold_sort_by`, designs are selected in completion order, and the pipeline emits
  a warning.
- Sorting without `--refold_max`: specifying `--refold_sort_by` without `--refold_max`
  does not filter designs. All candidates passing the filter are refolded, and the
  pipeline emits a warning.

If a filter references a column missing from the score table, the pipeline terminates
with an error listing available columns rather than excluding all designs without
explanation.

!!! warning "Specify `--refold_sort_by` with an `=`"
    Use `--refold_sort_by='-ipsae'`, not `--refold_sort_by '-ipsae'`. Without the `=`,
    Nextflow interprets the leading hyphen as a Nextflow CLI option.

    Metrics where lower values are preferred (`pae_interaction`, `pair_pae_min`, RMSD)
    require no prefix.

### Selection report

All candidate designs evaluated for refolding are logged in
`<refold_publish_dir>/refold_selection.tsv`:

| Column | Description |
|--------|-------------|
| `design_id` | Design identifier |
| `refold_selection` | `selected` or `rejected` |
| `refold_rank` | Rank position when `--refold_max` is set (ranked by `--refold_sort_by`, or arrival order without it) |
| `refold_sort_metric` | Metric used for ranking |
| `refold_sort_value` | Metric value for that design |

!!! warning "Modifying selection parameters on resume requires a new `--outdir`"
    `refold_scores.tsv`, `refold_rmsd.tsv`, and `refold_selection.tsv` are gathered
    using `collectFile(storeDir:)`. Rerunning with modified selection parameters into an
    existing output directory retains previously gathered TSV files, causing mismatched
    reports. When changing selection criteria, specify a new `--outdir`.

## Binder chain identification

`--refold_binder_chain` and `--refold_target_chain` apply specifically to
`--method bindcraft` and `--method germinal` (defaults: binder `B`, target `A`).
`rfd3` and `rfd4_proteina` infer chains from contig specifications, whereas `rfd`
and `rfd_partial` identify chains from AF2 initial guess complexes.

`--refold_target_chain` takes a comma-separated list, so a design built against a
multi-chain target is refolded against all of it:

```bash
--refold_target_chain A,C,D
```

`rfd4_proteina` and `rfd3` derive the full list from the contig, so a run against a
multi-chain target needs no flag.

`--refold_binder_chain` takes a comma-separated list too, for a design whose binder
is more than one chain:

```bash
--refold_binder_chain B,C
```

`rfd4_proteina` derives this from the contig as well: a contig with two designed
runs (`"A1-30, /0, 10-20, /0, 10-20"`) designs chains `B` and `C`, and both are
refolded. A chain cannot be named as both target and binder.

## Multi-chain targets

A target is an assembly, not a chain. Each target polymer chain is searched for its
own MSA once per run and that MSA is shared across every design, so the cost is one
search per target chain rather than one per design. The refolded complex is written
target chains first, in the order given, then the binder's chains, in design order:
a three-chain target gives chains `A`, `B`, `C` to the target and `D` to a
single-chain binder, and the interface metrics, DockQ and the pose RMSD all group
the binder against the rest.

## Multi-chain binders

The binder is an assembly too. A design with several designed chains contributes one
record per chain to `binders.fasta` (named `<design>_<chain>`), each chain gets its
own MSA search, and the chains follow the target's in the refolded complex: a
three-chain target with a two-chain binder gives `A`, `B`, `C` to the target and
`D`, `E` to the binder.

Everything downstream treats those chains as one body. The Rosetta interface is
`DE_ABC`, so `interface_dG` and the rest describe the whole binder against the whole
target rather than one chain of it; the secondary-structure fractions and the binder
sequence span every binder chain, in design order; and `iptm_binder` takes the best
pair with exactly one binder-side chain. With `--refold_binder_monomer` the binder is
folded on its own as the complex it is, not as a monomer.

A design missing one of the named binder chains is skipped rather than refolded
without it: chain lettering is positional, so folding it anyway would shift every
later chain by one.

Target chains are paired with each other in the MSA (the same treatment
`--method fold` gives a complex); the binder stays query-only unless
`--refold_create_binder_msa` is set, since a de novo binder has no homologs worth
finding.

### Entities a FASTA cannot carry

A chain holding a non-polymer entity - an N-glycan, a ligand, an ion - or a nucleic
acid has no protein sequence, so it cannot go into the refold's FASTA. It reaches the
engine through the folding spec below instead. `esmfold2`, `esmfold2_fast`, `af3`,
`protenix`, `openfold3`, `chai1` and `boltz` fold from the spec; `af2`, `af2_mono` and
`rf3` get the polymer chains alone, so naming such a chain in `--refold_target_chain`
stops the run:

```
ERROR: target chain(s) E,F,G have no amino-acid sequence. ... the refolded complex
with boltz would be missing it ...
```

Refolding without those entities measures a different complex from the one the binder
was designed against, which is why it has to be asked for:

```bash
--refold_drop_unsupported_entities
```

With it set, the chains left out are listed in `refold/input/dropped_chains.txt` and
stamped into a `refold_dropped_chains` column on every row of `refold_scores.tsv`, so
a partial refold cannot be mistaken for a complete one later. The comparison then
superimposes on the chains that were actually folded.

When every engine in the run folds the spec, nothing is dropped: the chain is absent
from `targets.fasta` and present in the prediction, so there is no error and no
`refold_dropped_chains` column. In a mixed run (`--refold_with esmfold2,boltz`) the
engines that cannot carry it decide, and the column reflects what they lost.

### Scoring the binder's interface, not the target's

`<tool>_iptm_max` is the whole complex's ipTM, an average over every inter-chain pair.
On a multi-chain target that is mostly the target agreeing with itself: a 6XNG refold
reported 0.81 while the binder's own pairs with the three target chains were 0.09, 0.13
and 0.15, and the target's internal pairs were 0.95 to 0.98.

`<tool>_iptm_binder_max` is the binder's own best pair, reported beside it. The engines
that give a per-pair matrix (`esmfold2`, `esmfold2_fast`, `chai1`, `af3`, `openfold3`)
fill it; `af2` and `rf3` do not report one, so it is empty for them, and for that reason
it is not a `--refold_consensus_metric` choice. `<tool>_ipsae_max` is already the
binder's best pair rather than the whole complex's.

Because of that, `<tool>_ipsae_max` reads exactly 0 for a binder with no confident
interface against any target chain: ipsae.py scores a pair with no residues inside the
PAE cutoff as 0, and the binder's best such pair is still 0. That is the honest number.
Before the pair was chosen by binder chain, the same prediction reported the target's
own best internal interface instead, so a binder that had not docked at all could score
0.85.

### The folding spec

What the FASTA cannot say is written out instead, as an AlphaFold3 input JSON at
`refold/input/refold_spec.json`: every polymer chain, every non-polymer entity with its
CCD codes, and the covalent bonds between them. It is written whenever the designs are
mmCIF (a PDB has no CCD codes and no `_struct_conn`, so there is nothing to read a
glycan out of), alongside `refold_spec_bonds.json` saying where each bond came from and
`refold_spec_drops.json` listing anything the conversion could not express.

```bash
--refold_bonds_from input/6xng_target.cif
```

Bond topology is inherited from the structure the designs were built from, not read off
the design. RFD4-Proteina's design mmCIF declares the bonds inside each N-glycan but not
the three Asn-NAG bonds attaching them to the protein, and diffusion moves the sugars 2.6
to 4.4 A off their attachment point, so a chemically defensible 2.0 A cutoff finds none
of the three and a cutoff loose enough to find them would invent bonds on any other
structure. `--refold_bonds_from` names the structure that declares them correctly - the
same file `--rfd4_config` points at - and falls back to `--input_pdb`.

Every bond is checked before the spec is used. A bond carries a residue position and an
atom name, and nothing in the file makes them agree, so an off-by-N in the numbering
gives a spec that parses, converts and folds - against the wrong residue. Asparagine has
an ND2 and arginine does not, so the component dictionary settles it; a bond that cannot
be right fails the task, and `refold_spec_bond_check.json` records every endpoint.

`--refold_with esmfold2` folds from the spec. Everything the FASTA could not carry -
the non-polymer entities and the nucleic acid chains - takes the chain ids after the
pair FASTA's, its bonds and modifications come with them, and the binder is the FASTA's
own. A DNA or RNA target chain is carried rather than matched, since no FASTA record
could hold it, so a protein binder designed against a nucleoprotein complex is refolded
against the whole thing. Chains are matched between the two by sequence rather than by
position, so a target listed in a different order still lands correctly and a chain that
matches nothing is reported rather than mapped onto whichever letter was free. The spec
is built from one design, so that design's binder matches no sibling and drops out: a
bond inside the binder (a designed disulphide, say) goes with it, and the task log names
every bond dropped that way.

`af2`, `af2_mono` and `rf3` ignore the spec and fold the FASTA's chains alone. The rest
each translate it into their own input format, and two of them cannot carry all of it:

| Engine | Glycans (multi-CCD) | Single-CCD ligand | DNA / RNA | Modified residues | Covalent bonds |
|---|---|---|---|---|---|
| `esmfold2`, `esmfold2_fast` | yes | yes | yes | yes | yes |
| `af3`, `protenix` | yes | yes | yes | yes | yes |
| `boltz` | yes | yes | yes | yes | CCD ligands only |
| `chai1` | yes | yes | yes | yes | between chains only |
| `openfold3` | **no** | yes | yes | yes | **no** |

`openfold3` has no way to express a multi-CCD entity or a covalent ligand bond, so those
chains are dropped from its fold (and only its fold) under
`--refold_drop_unsupported_entities`.

`chai1` and `boltz` each have one narrower limit. Boltz documents bond constraints for
CCD ligands and canonical residues, so a bond to a SMILES ligand is dropped. Chai-1 has
no input for an intra-chain bond - a designed disulphide, say - and was not trained on
one, so those are dropped too. Both say so in the task log.

Chai-1 also needs the spec translated rather than read, since its entities are FASTA
records rather than JSON. A sugar becomes a `>glycan|` record whose string
(`NAG(4-1 NAG(4-1 BMA))`) carries the bonds inside the glycan; a modified residue goes
inline in its polymer sequence as `(SEP)`; and any other CCD-coded ligand is converted
to SMILES from the component dictionary and written as `>ligand|`, so the predicted
mmCIF labels it a non-polymer rather than a saccharide. Chai-1 names such a residue
`LIG`, which would lose the component's identity, so its CCD code is written back into
the predicted mmCIF afterwards. Chain-to-chain bonds become a Chai-1 restraints CSV. The one exception is a covalently bonded non-sugar: `>glycan|` is
the only Chai-1 entity whose leaving atoms are dropped when a bond forms, so those take
it anyway, and the task log warns that the output mmCIF will call it a saccharide.

A BindCraft interface score on a complex holding a glycan has one gap worth knowing
about: PyRosetta runs with `-ignore_unrecognized_res`, so a component it has no params
for is skipped rather than refused. NAG loads; the BMA at an N-glycan's branch point
does not. Anything left out is named in the task log and in an
`interface_ignored_residues` column.

## Target sequence configuration

By default, the refold target sequence matches the target from design generation:
the target chain sequence is parsed from selected design structures, and the consensus
sequence across designs is used for refolding. When designs report divergent target
sequences, the pipeline logs a warning and uses the most frequent sequence.

`--refold_target_fasta` supplies an alternate target sequence:

```bash
--refold_target_fasta full_length_target.fasta
```

One record per target polymer chain, in `--refold_target_chain` order. A count that
does not match is an error rather than a silent truncation, since the wrong pairing
would refold the binder against a target it was never designed against.

This option allows testing binders against full-length targets when initial designs
were generated against truncated domains, assessing whether binding geometry is
maintained in the complete protein context.

The FASTA describes **one target assembly**. Because each binder is folded against
that target and scores are recorded one row per design in `refold_scores.tsv`,
evaluating multiple target variants requires separate pipeline executions with
distinct `--outdir` locations.

The pipeline verifies that the target sequence from the design structures appears as
a subsequence within the provided FASTA. If not found, a warning is logged.

### Target structures and MSAs

Three fold-stack parameters configure target inputs:

| Parameter | Description |
|-----------|-------------|
| `--refold_templates` | Template structures matched to folded chains by sequence. Providing a full-length target structure enables prediction engines to model regions omitted during initial design. Only the target chain is templated unless `--refold_binder_templates` is set. |
| `--refold_target_msa` | Precomputed A3M alignment for the target. The first record must match the target sequence. One A3M describes one chain, so a multi-chain target stops the run rather than reusing it for every chain - use `--refold_create_target_msa` there. Mutually exclusive with `--refold_create_target_msa`. |
| `--refold_create_target_msa` | Generates a target MSA using `--refold_msa_method` alongside `--refold_use_msa_server`, `--colabfold_envdb`, or `--uniref30`. |

In a design workflow the fold stack only ever runs for the refold, so these carry the
`--refold_` prefix and the plain fold-stack names (`--templates`, `--target_msa`,
`--create_target_msa`) are not read there.

!!! warning "Full-complex RMSD columns require equal sequence lengths"
    When `--refold_target_fasta` provides a target longer than the design structure,
    whole-complex alignment metrics requiring identical residue counts
    (`<tool>_complex_rmsd_all` and `<tool>_complex_tm_score_all`) evaluate to `NaN`.
    Structurally aligned pruned variants and target-aligned binder RMSD
    (`<tool>_target_aligned_binder_rmsd_*`) remain valid because the binder chain
    length is unchanged. The DockQ columns likewise remain valid: residues are paired
    by sequence alignment and each pair contributes the atoms both structures carry,
    so a longer target simply contributes the part it shares with the design.

!!! note "DockQ's receptor and ligand are the target and the binder"
    `--refold_target_chain` is the receptor and `--refold_binder_chain` the ligand,
    where the reference DockQ implementation instead always takes the larger chain as
    the receptor. `fnat` and `iRMSD` are symmetric and agree either way; `LRMSD`, and
    so the DockQ score, differ when the binder is the larger of the two. Requires
    `nf-binder-design-utils:0.1.8` or later, which carries `peppr`.

## Output columns

Prediction engines generate standardized columns in `combined_scores.tsv`, prefixed
with the engine name:

| Column | Description |
|--------|-------------|
| `<tool>_iptm_max`, `<tool>_ipsae_max`, `<tool>_plddt_max`, ... | Prediction confidence metrics, per `--refold_metrics` |
| `<tool>_target_aligned_binder_rmsd_all` | Binder RMSD relative to the design pose after superimposing on the target |
| `<tool>_target_aligned_binder_dockq` | DockQ of the refolded complex against the design pose, 0 to 1. The usual reading is <0.23 incorrect, 0.23-0.49 acceptable, 0.49-0.80 medium, >=0.80 high |
| `<tool>_target_aligned_binder_dockq_fnat`, `_dockq_fnonnat`, `_dockq_irmsd`, `_dockq_lrmsd` | The components DockQ is built from: fraction of design contacts recovered, fraction of predicted contacts that are not in the design, interface backbone RMSD and ligand (binder) RMSD |
| `<tool>_target_aligned_binder_interface_lddt` | Interface lDDT of the refolded complex against the design |
| `<tool>_target_aligned_binder_clash_count` | Atom clashes within the refolded complex. A property of the prediction alone, not a comparison |
| `<tool>_complex_rmsd_all` | Whole-complex RMSD relative to the design |
| `<tool>_monomer_vs_design_rmsd_all` | RMSD of binder folded alone versus its designed conformation |
| `<tool>_monomer_vs_complex_rmsd_all` | RMSD of binder folded alone versus binder in the refolded complex |
| `<tool>_interface_dG`, `<tool>_interface_dSASA`, ... | BindCraft interface metrics evaluated on the refolded complex |
| `<tool>_selected_batch`, `<tool>_selected_model` | Sample identifier corresponding to the reported RMSD and interface metrics |
| `consensus_z`, `n_tools` | Cross-engine consensus z-score and count of contributing tools, prioritizing designs supported by multiple independent predictors |

`refold_sample_scores.tsv`, published in the same directory, records individual sample
predictions (keyed by `id`, `tool`, `batch`, `model`) without aggregation, enabling
custom post-processing. It carries the `seed` column through from the fold score table,
so each sample can be traced to the seed that produced it.

### Where the predicted structures go

The refold folds two different things, so `refold/predictions/` is split in two:

| Directory | Contents |
|-----------|----------|
| `refold/predictions/complex/` | The co-folded target + binder complex, one file per sample per engine |
| `refold/predictions/monomer/` | The binder folded on its own, when `--refold_binder_monomer` is on |

The `predictions_file` column of the fold score tables is the path relative to
`refold/predictions/`, so it includes the subdirectory (`complex/openfold3_....cif`).
Every other method keeps the flat `fold/predictions/` layout, where the column is a
bare filename.

## Reporting parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--refold_with` | none | Comma-separated list of prediction engines |
| `--refold_metrics` | iptm/ipsae/plddt/ptm/pae | Summary metrics included in `combined_scores.tsv` |
| `--refold_structure_stat` | `selected` | Method for aggregating structural metrics across samples: `selected`, `min`, `first`, `mean`, or `max` |
| `--refold_binder_monomer` | `true` | Folds each binder alone for monomer-versus-complex and monomer-versus-design RMSD comparisons |
| `--refold_monomer_single_sequence` | `true` | Predicts binder monomer structures from sequence alone without MSA generation |
| `--refold_interface_scoring` | `true` | Calculates BindCraft interface metrics on refolded complexes |
| `--refold_dockq` | `true` | Calculates DockQ, its components, interface lDDT and a clash count for the target-aligned binder comparison |
| `--refold_output_rmsd_aligned` | `false` | Saves superimposed coordinate files from RMSD comparisons |
| `--refold_n_predictions` | `5` | Structures per design per engine, as that many independent seeds of one sample each. Engines that accept a seed list (`esmfold2`, `openfold3`, `protenix`) run them in a single job rather than one per seed. AF2 is the exception: it emits its 5 trained models per run, so `--refold_af2_keep_models` decides how many runs |

With `--refold_structure_stat selected`, RMSD and interface metrics are extracted from
the top-ranked sample (ranked by `--refold_consensus_metric`, default ipSAE) rather than
aggregated across samples independently. Because structural metrics describe a specific
molecular conformation, taking independent minimums across different metrics would produce
inconsistent composite values. Setting `min`, `mean`, `max`, or `first` applies that
statistical operator across all structural columns.

## Fold stack configuration

Refolding uses the same underlying prediction pipeline as `--method fold` and
`--method fold_pulldown`. Alignment and template configurations derive from standard
fold stack parameters. In a design workflow the fold stack only ever runs for the
refold, so every one of those flags carries a `--refold_` prefix there, and the
unprefixed spelling is **not read**:

| Design workflows | `--method fold` / `--method fold_pulldown` |
|------------------|--------------------------------------------|
| `--refold_n_predictions` | `--n_predictions` |
| `--refold_msa_method` | `--msa_method` |
| `--refold_create_target_msa` | `--create_target_msa` |
| `--refold_create_binder_msa` | `--create_binder_msa` |
| `--refold_target_msa` | `--target_msa` |
| `--refold_use_msa_server` | `--use_msa_server` |
| `--refold_templates` | `--templates` |
| `--refold_msa_subsample` | `--msa_subsample` |
| `--refold_msa_subsample_include_full` | `--msa_subsample_include_full` |
| `--refold_consensus_metric` | `--consensus_metric` |
| `--refold_z_stat` | `--z_stat` |
| `--refold_z_scope` | `--z_scope` |
| `--refold_min_pool` | `--min_pool` |
| `--refold_output_rmsd_aligned` | `--output_rmsd_aligned` |
| `--refold_af2_*` (`model_preset`, `db_preset`, `max_template_date`, `random_seed`, `num_predictions_per_model`, `keep_models`, `no_relax`, `publish_pkl`, `monomer_model_preset`, `chain_break_offset`) | `--af2_*` |
| `--refold_protenix_*` (`seeds`, `cycle`, `step`, `batch_size`, `model_name`, `use_msa`, `need_atom_confidence`) | `--protenix_*` |
| `--refold_boltz_*` (`batch_size`, `seed`, `recycling`, `sampling_steps`) | `--boltz_*` |
| `--refold_rf3_*` (`ckpt_path`, `num_steps`, `n_recycles`, `batch_size`, `early_stopping_plddt_threshold`, `seed`) | `--rf3_*` |
| `--refold_esmfold2_*` (`batch_size`, `seeds`, `single_sequence`, `num_loops`, `num_sampling_steps`, `msa_max_depth`) | `--esmfold2_*` |
| `--refold_chai1_*` (`batch_size`, `seeds`, `num_trunk_recycles`, `num_diffn_timesteps`) | `--chai1_*` |
| `--refold_openfold3_batch_size`, `--refold_openfold3_seeds` | `--openfold3_*` |
| `--refold_af3_*` (`batch_size`, `seeds`, `num_recycles`, `paired_msa`, `templates`, `run_data_pipeline`) | `--af3_*` |
| `--refold_binder_templates`, `--refold_template_min_identity`, `--refold_template_min_coverage`, `--refold_template_min_aligned`, `--refold_template_max_per_chain` | `--binder_templates`, `--template_*` |
| `--refold_boltz_template_force`, `--refold_boltz_template_threshold` | `--boltz_template_*` |
| `--refold_use_remote_server` | `--use_remote_server` |
| `--refold_fold_seed_list` | `--fold_seed_list` |

One rule decides which name is read: where a `--refold_` copy is declared, that is the
**only** one read, so a design-time flag of the same name cannot leak into the refold -
`--rf3_batch_size` in `--method rfd3` is MPNN designs per RF3 task, not samples per fold
job. Where no `--refold_` copy is declared, as under `--method fold` and
`--method fold_pulldown`, the plain name is read.

!!! warning "Breaking change"

    The unprefixed spellings used to work in a design workflow, some as aliases and
    some as the only name. They no longer do. Passing one - `--n_predictions`,
    `--af2_keep_models`, `--protenix_batch_size`, `--templates`, `--af3_paired_msa`
    and the rest - now fails the run with the `--refold_` name to use instead, rather
    than being silently ignored.

    `--refold_fold_seed_list` reads awkwardly. The prefix is mechanical, `refold_` in
    front of the plain name, which is what keeps the lookup a single rule with no
    special cases.

Three groups deliberately stay unprefixed:

- **Model, database and cache locations** (`--af2_db_path`, `--af2_data_dir`, the five
  `--af2_*_subpath` flags, `--af3_model_dir`, `--af3_db_dir`, `--af3_jax_cache_dir`,
  `--esmfold2_weights_dir`, `--openfold3_kernel_cache_dir`, `--uniref30`,
  `--colabfold_envdb`), and the hardware workarounds `--af3_flash_attention`,
  `--esmfold2_kernel_backend` and `--boltz_num_workers`. These say what this machine is,
  not what to predict. Site configuration shared with `--method fold`.
- **FoldSeek** (`--do_foldseek`, `--foldseek_*`). FoldSeek runs as its own step in the
  design workflows, on the design outputs rather than on refolded structures, so a
  `--refold_` prefix would claim a relationship that does not exist.
- **EnGens** (`--skip_engens`, `--engens_*`). Reachable through the fold stack during a
  refold, but off by default in design workflows and otherwise identical to its
  `--method fold` behaviour.


## Renamed and deprecated parameters

Parameters previously prefixed with `--full_refold_*` have been renamed to
`--refold_*` (`--full_refold_with` is `--refold_with`, `--full_refold_max` is
`--refold_max`, and `--full_refold_filter_sort` is `--refold_sort_by`).

Deprecated parameters accepted with a warning:

| Deprecated | Replacement |
|------------|-------------|
| `--refold_af2ig_filters` | `--refold_filter` |
| `--refold_oracles` | `--refold_with` |
| `--refold_oracles_max` | `--refold_max` |

Removed parameters, still spelled differently from the flag that replaced them:

| Removed | Replacement |
|---------|-------------|
| `--refold_target_templates` | `--refold_templates` |
| `--refold_alignment` | `--refold_target_msa` |

`--refold_target_fasta` remains under its own name because target sequence substitution
is unique to refolding (see [Target sequence configuration](#target-sequence-configuration)).

`--boltz_refold_batch_size` has been removed. Use `--refold_boltz_batch_size` to
configure sample batching per job.

## See also

- [RFdiffusion Workflows](../workflows/rfdiffusion.md)
- [RFdiffusion3 Workflow](../workflows/rfd3.md)
- [RFD4-Proteina Workflow](../workflows/rfd4-proteina.md)
- [Fold Workflow](../workflows/fold.md): details on prediction engine flags
