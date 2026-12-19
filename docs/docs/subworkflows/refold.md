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

`--refold_binder_chain` and `--refold_target_chain` override chain roles in any
refold-enabled workflow. Defaults are binder `B` and target `A` in `bindcraft`
and `germinal` (pass `--refold_target_chain A,B` in `germinal` when the target has
multiple chains), inferred from contigs in `rfd3` and `rfd4_proteina`, and inferred
from AF2 initial guess complexes in `rfd` and `rfd_partial`. Note that `rfd`,
`rfd_partial`, and `bindcraft` concatenate multi-chain targets into one chain in
their PDB design outputs, so separate target chains are preserved automatically by
`rfd3`, `rfd4_proteina`, and `germinal` (when configured), whereas `rfd`, `rfd_partial`,
and `bindcraft` require a single-record `--refold_target_fasta` matching that
concatenated chain (passing a multi-record FASTA fails record-count validation).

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

When `--refold_create_target_msa` is enabled (both target and binder MSA searches
default to `false`), each target protein chain is searched for its own MSA once
per run and shared across all designs. The refolded complex lists target chains
first, in the order specified, followed by binder chains in design order: a
three-chain target with a single-chain binder yields target chains `A`, `B`, `C`
and binder chain `D`. Interface metrics, DockQ, and pose RMSD evaluate the binder
chains against the remaining chains.

## Multi-chain binders

A design with multiple designed chains writes one record per chain to
`binders.fasta` (named `<design>_<chain>`). Binder chains fold single-sequence by
default (generating an MSA per chain only when `--refold_create_binder_msa` is
enabled) and follow the target chains in the refolded complex: a three-chain
target with a two-chain binder assigns `A`, `B`, `C` to the target and `D`, `E`
to the binder.

Downstream scoring treats all binder chains as a single group:

- The Rosetta interface is `DE_ABC`, so `interface_dG` and related metrics
  cover the full binder against the full target.
- Secondary-structure fractions and reported binder sequences span all binder
  chains in design order.
- `iptm_binder` reports the highest chain-pair ipTM across target-binder pairs.
- With `--refold_binder_monomer`, the multi-chain binder is folded on its own
  as a complex.

A design missing any named binder chain is skipped so positional chain
numbering stays aligned across designs.

When `--refold_create_target_msa` is enabled, target chains are paired with each
other in the MSA as in `--method fold`; the binder remains single-sequence unless
`--refold_create_binder_msa` is enabled.

### Non-protein entities

Chains containing non-polymer entities (N-glycans, ligands, ions) or nucleic
acids have no amino-acid sequence and cannot be represented in `targets.fasta`.
They are passed to prediction engines via the folding specification described
below. `esmfold2`, `esmfold2_fast`, `af3`, `protenix`, `openfold3`, `chai1`,
`boltz`, and `rf3` consume the folding specification. `af2` and `af2_mono`
predict protein chains only, so requesting them alongside a non-protein target
chain fails with an error:

```
ERROR: target chain(s) E,F,G have no amino-acid sequence. ... the refolded complex
with af2 would be missing it ...
```

Refolding without those entities evaluates a different complex than the
designed one. To allow engines that lack support to drop unsupported entities
and fold the remaining chains, pass:

```bash
--refold_drop_unsupported_entities
```

Input preparation records omissions in `refold/input/dropped_chains.txt`.
The [entity report](#entity-report) shows which omissions apply to each engine.
Structural comparison superimposes on the chains that were folded.

### Binder interface scoring

`<tool>_iptm_max` is the whole-complex ipTM averaged over all inter-chain
pairs. On a multi-chain target, target-target pairs dominate this value even
when the binder does not dock against the target.

Two binder-specific interface metrics are reported alongside `<tool>_iptm_max`:

- **`<tool>_iptm_binder_max`**: highest target-binder chain-pair ipTM from the
  engine's per-pair matrix. Reported by `esmfold2`, `esmfold2_fast`, `chai1`,
  `af3`, `openfold3`, `protenix`, and `boltz`. Blank for `af2`, `af2_mono`, and
  `rf3` (which do not output a chain-pair ipTM matrix).
- **`<tool>_ipsae2_max`**: whole-binder-vs-whole-target ipSAE2 score, computed
  for all engines from the predicted structure and PAE matrix.
- **`<tool>_ipsae_max`**: highest target-binder chain-pair ipSAE from
  `ipsae.py`. Evaluates to `0` when no target-binder residue pairs fall within
  the PAE cutoff.

### Folding specification

For mmCIF design inputs, non-protein entities, nucleic acids, modified
residues, and covalent bonds are exported as an AlphaFold3-dialect JSON at
`refold/input/refold_spec.json` (PDB inputs lack CCD codes and `_struct_conn`
records). Two diagnostic files are written alongside it:
`refold_spec_bonds.json` (provenance of each bond) and `refold_spec_drops.json`
(entities omitted during conversion).

```bash
--refold_bonds_from input/6xng_target.cif
```

Covalent bond topology is inherited from the reference structure specified by
`--refold_bonds_from` when design tools omit attachment bonds (for example,
RFD4-Proteina writes intra-glycan bonds but omits Asn-NAG linkage records). In
`rfd4_proteina` and `rfd3`, `--refold_bonds_from` defaults automatically to the
target input mmCIF when present, and falls back to `--input_pdb`. When an mmCIF
original target is available, `REFOLD_SPEC` extracts a target-only spec directly
from that original structure restricted to the design's target assembly (preserving
crops, PTMs, explicitly requested non-protein chains, and covalently linked or
nearby ligands/glycans/ions, and excluding waters and unrelated chains). This
recovers target entities that an intermediate prediction lost and works for PDB
designs too. The provenance of the spec (`original_target`, `replacement`, or
`design`) and any recovered entities are written to
`refold/input/refold_spec_source.json`.

Before folding starts, every bond endpoint is validated against the Chemical
Component Dictionary (CCD) to catch residue numbering mismatches between the
bond record and the sequence. Invalid endpoints fail the task; valid endpoints
are logged in `refold_spec_bond_check.json`.

Every spec-capable engine (`esmfold2`, `esmfold2_fast`, `af3`, `protenix`,
`openfold3`, `chai1`, `boltz`, and `rf3`) overlays the specification onto the
pair FASTA using target/binder chain roles and author-to-spec chain-ID mapping.
Protein chains are matched by exact sequence (or unique >=4-aa subsequence for
`--refold_target_fasta` extensions); unmatched required target protein chains or
role-eligible identical-sequence copies with different PTMs/bonds fail fast,
and non-polymer and nucleic-acid entities take the chain IDs after the FASTA records
along with their bonds and modifications. Because the spec is extracted from a
single representative design structure, any PTMs or covalent bonds on binder
chains fail strict validation unless `--refold_drop_unsupported_entities` is set
(which strips binder chemistry and exclusively binder-bonded ligands so all
designs in the batch fold the same chemical system).

`af2` and `af2_mono` ignore the spec and fold protein chains only. Support
across the remaining eight engines is summarized below:

| Engine | Glycans (multi-CCD) | Single-CCD ligand | DNA / RNA | Modified residues | Covalent bonds |
|---|---|---|---|---|---|
| `esmfold2`, `esmfold2_fast` | yes | yes | yes | yes | yes |
| `af3` | yes | yes | yes | yes | yes |
| `protenix` | yes | yes | yes | yes | CCD ligands only |
| `boltz` | yes | yes | yes | yes | CCD ligands only |
| `rf3` | yes | yes | yes | yes | CCD ligands only |
| `chai1` | yes | yes | yes | yes | between chains only |
| `openfold3` | **no** | yes | yes | yes | **no** |

Engine-specific limits:

- **`openfold3`**: does not support multi-CCD entities or covalent bonds. Under
  `--refold_drop_unsupported_entities`, only those unsupported entities/bonds
  are dropped for OpenFold3 while remaining ligands and nucleic acids are kept.
- **`boltz`, `protenix`, and `rf3`**: covalent bond constraints apply to CCD ligands and
  polymer residues only; bonds involving SMILES ligands require
  `--refold_drop_unsupported_entities` to drop the bond.
- **`chai1`**: supports inter-chain covalent bonds between proteins/glycans/ligands via a restraints CSV, but
  not intra-chain bonds (such as disulphides) or nucleic-acid covalent bonds. CCD ligands are converted to
  SMILES for input and their CCD residue names are restored in the predicted
  mmCIF afterwards. Covalently bonded non-sugar CCD ligands are emitted as
  `>glycan|` records with a warning so leaving atoms are handled properly. Per-engine
  omissions are written to `refold/chai1/<id>/chai_dropped_chains.txt`.

#### Entity report

`refold/entity_report.tsv` lists each engine's status, dropped chains, dropped
features and notes. Chain IDs refer to the shared folding specification.
An omitted bond can appear under `dropped_features` while both chains are retained.

- `full` means the report lists no omissions for this engine. It cannot confirm
  that everything in the original target reached the specification.
- `partial` means the engine omitted chains or features. Its
  `<engine>_dropped_entities` column in `refold_scores.tsv` lists both on every
  design row.
- `protein_only` means no folding specification was available. When all engines
  have this status or the report is unavailable, `refold_scores.tsv` includes
  `refold_dropped_chains` only if `input/dropped_chains.txt` has entries.

Binder chemistry removed before the engine checks is recorded separately in
`refold/input/refold_spec_bond_check.json`.

#### Known limitations

- **Unmapped `--refold_bonds_from` endpoints:** PXMeter skips inheriting a bond from
  `--refold_bonds_from` if the attachment residue was cropped out of the design
  structure without adding it to `refold_spec_bond_check.json`. Inspect
  `refold/input/refold_spec_bonds.json` to confirm inherited bonds.
- **Multi-chain binders in design workflows:** `rfd3` and `rfd4_proteina` emit a
  warning when multiple binder chains are specified because structural filters and
  design-level sequence tables use only the first binder chain, while `REFOLD` folds
  all binder chains.

During BindCraft interface scoring, PyRosetta runs with
`-ignore_unrecognized_res`, so components without Rosetta parameter files (such
as BMA at N-glycan branch points) are skipped. Any skipped residues are
reported in the task log and in `<tool>_interface_ignored_residues`.

## Target sequence configuration

By default, the refold target sequence matches the target from design generation:
every selected design must agree on the target protein sequence and on target
non-protein/modified residue composition (ligands, ions, glycans, DNA/RNA, and PTMs),
because `REFOLD` builds one shared target assembly and folding spec per batch.
Disagreement fails fast with instructions to split the batch by target/ligand condition
(or pass `--refold_target_fasta`, which relaxes sequence disagreement to a warning for
the subsequence check).

`--refold_target_structure` replaces the entire target assembly (sequences, PTMs,
ligands, nucleic acids, and covalent bonds) with the complete target-only mmCIF
(optionally gzipped, never cropped to the design slice) and is automatically
included in `--refold_templates` for template-capable engines (`esmfold2` and
`esmfold2_fast` do not use templates). It is mutually exclusive with
`--refold_target_fasta` and `--refold_bonds_from`, does not strip chains by design
binder IDs, and works with PDB designs too. At workflow startup (before design
generation begins), `refoldEngines()` inspects `--refold_target_structure` (or
`--input_pdb` when `--refold_target_structure` is unset) and fails fast if any
selected engine in `--refold_with` cannot represent its entities or bonds unless
`--refold_drop_unsupported_entities` is set:

```bash
--refold_target_structure replacement_target.cif
```

`--refold_target_fasta` supplies an alternate target sequence:

```bash
--refold_target_fasta full_length_target.fasta
```

One record per target protein chain, in `--refold_target_chain` order (excluding non-protein/nucleic-acid chains, which come from the folding spec). A count that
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
a subsequence within the provided FASTA. If not found, `prepare_inputs` logs a
warning (and spec-backed engine input builders subsequently fail if a required
target protein chain in the spec does not match).

### Target structures and MSAs

Three fold-stack parameters configure target inputs:

| Parameter | Description |
|-----------|-------------|
| `--refold_templates` | Template structures matched to folded chains by sequence. Providing a full-length target structure enables prediction engines to model regions omitted during initial design. Only the target chain is templated unless `--refold_binder_templates` is set. |
| `--refold_target_msa` | Precomputed A3M alignment for the target. The first record must match the target sequence. Single-chain targets only; for multi-chain targets use `--refold_create_target_msa`. Mutually exclusive with `--refold_create_target_msa`. |
| `--refold_create_target_msa` | Generates a target MSA using `--refold_msa_method` alongside `--refold_use_msa_server`, `--colabfold_envdb`, or `--uniref30`. |

In design workflows, fold-stack parameters use the `--refold_` prefix and the unprefixed names (`--templates`, `--target_msa`, `--create_target_msa`) are rejected.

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
| `<tool>_iptm_max`, `<tool>_iptm_binder_max`, `<tool>_ipsae_max`, `<tool>_ipsae2_max`, `<tool>_plddt_max`, ... | Prediction confidence metrics, per `--refold_metrics` |
| `<tool>_target_aligned_binder_rmsd_all` | Binder RMSD relative to the design pose after superimposing on the target |
| `<tool>_target_aligned_binder_dockq` | DockQ of the refolded complex against the design pose (0 to 1: `<0.23` incorrect, `0.23-0.49` acceptable, `0.49-0.80` medium, `>=0.80` high) |
| `<tool>_target_aligned_binder_dockq_fnat`, `_dockq_fnonnat`, `_dockq_irmsd`, `_dockq_lrmsd` | DockQ components: recovered native contact fraction, non-native contact fraction, interface backbone RMSD, and binder RMSD |
| `<tool>_target_aligned_binder_interface_lddt` | Interface lDDT of the refolded complex against the design |
| `<tool>_target_aligned_binder_clash_count` | Atom clashes within the refolded complex |
| `<tool>_complex_rmsd_all` | Whole-complex RMSD relative to the design |
| `<tool>_monomer_vs_design_rmsd_all` | RMSD of binder folded alone versus its designed conformation |
| `<tool>_monomer_vs_complex_rmsd_all` | RMSD of binder folded alone versus binder in the refolded complex |
| `<tool>_interface_dG`, `<tool>_interface_dSASA`, ... | BindCraft interface metrics evaluated on the refolded complex |
| `<tool>_interface_ignored_residues` | Unrecognized residues (e.g. `BMAx1`) skipped by PyRosetta during interface scoring |
| `<tool>_selected_batch`, `<tool>_selected_model` | Sample identifier corresponding to the reported RMSD and interface metrics |
| `<engine>_dropped_entities` | Chains and features omitted by an engine with `partial` status in the [entity report](#entity-report) |
| `refold_dropped_chains` | Fallback for omissions recorded during input preparation when the report is missing or all engines have `protein_only` status |
| `consensus_z`, `n_tools` | Cross-engine consensus z-score and count of contributing tools |

`refold_sample_scores.tsv`, published in the same directory, records individual sample
predictions (keyed by `id`, `tool`, `batch`, `model`) without aggregation, including
the `seed` column from the fold score table.

### Prediction output layout

Predicted structures under `refold/predictions/` are split into two subdirectories:

| Directory | Contents |
|-----------|----------|
| `refold/predictions/complex/` | Co-folded target + binder complex structures (one file per sample per engine) |
| `refold/predictions/monomer/` | Binder structures folded without the target (when `--refold_binder_monomer` is enabled) |

In the refold score tables, `predictions_file` is relative to `refold/predictions/`
and includes the subdirectory prefix (for example `complex/openfold3_....cif`).
Standalone `--method fold` and `--method fold_pulldown` use a flat `predictions/`
directory with bare filenames.

## Reporting parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--refold_with` | none | Comma-separated list of prediction engines |
| `--refold_metrics` | `iptm_max,iptm_mean,iptm_binder_max,iptm_binder_mean,ipsae_max,ipsae_mean,ipsae2_max,ipsae2_mean,plddt_max,plddt_mean,ptm_max,pae_mean,n` | Summary metrics included in `combined_scores.tsv` |
| `--refold_structure_stat` | `selected` | Method for aggregating structural metrics across samples: `selected`, `min`, `first`, `mean`, or `max` |
| `--refold_binder_monomer` | `true` | Folds each binder alone for monomer-versus-complex and monomer-versus-design RMSD comparisons |
| `--refold_monomer_single_sequence` | `true` | Predicts binder monomer structures from sequence alone without MSA generation |
| `--refold_interface_scoring` | `true` | Calculates BindCraft interface metrics on refolded complexes |
| `--refold_dockq` | `true` | Calculates DockQ, its components, interface lDDT, and clash count for the target-aligned binder comparison |
| `--refold_bonds_from` | input structure | Reference mmCIF supplying `_struct_conn` bond topology for the folding spec |
| `--refold_drop_unsupported_entities` | `false` | Allow engines that cannot model non-protein entities or covalent bonds to drop them instead of failing |
| `--refold_output_rmsd_aligned` | `false` | Saves superimposed coordinate files from RMSD comparisons |
| `--refold_n_predictions` | `5` | Structures per design per engine, as independent seeds of one sample each. Engines accepting a seed list (`esmfold2`, `esmfold2_fast`, `openfold3`, `protenix`, `af3`) run all seeds in a single job. AF2 emits 5 trained models per run, so `--refold_af2_keep_models` determines how many runs are launched |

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
| `--refold_bonds_from` | `--bonds_from` |
| `--refold_drop_unsupported_entities` | `--drop_unsupported_entities` |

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
