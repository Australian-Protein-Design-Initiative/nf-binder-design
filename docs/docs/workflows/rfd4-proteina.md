# RFD4-Proteina Workflow

!!! warning "Under development"
    The RFD4-Proteina workflow is currently under development. It is not feature complete and is not yet well tested.

The `--method rfd4_proteina` workflow designs binders with
[RFD4-Proteina](https://github.com/RosettaCommons/RFD4-Proteina), the flow-matching biomolecular
design model from the Baker Lab and NVIDIA GenAIR.

RFD4-Proteina co-designs sequence and structure in a single pass. Unlike `--method rfd3`, there is
no separate inverse-folding step between generation and scoring: each generated design contains
both backbone coordinates and an assigned binder sequence.

## Workflow overview

1. Generation: `rfd4-generate` samples designs from a condition specification, and internally refolds these with OpenFold3 or AlphaFold3. Requested design batches
   are partitioned across Nextflow tasks with independent random seeds to run in parallel across GPUs.
2. Filtering (optional): structural filters evaluated on the generated binder chain (for example, `rfd4_oracle_ppi_min_ipae_coi<=1.5`).
3. External refolding (optional): independent structure predictors re-fold the complex and the binder monomer,
   evaluating prediction confidence, RMSD, and interface metrics using the shared
   [refold scoring](../subworkflows/refold.md) subworkflow.
4. FoldSeek (optional): structural similarity search against CATH50 or other target databases.
5. Aggregation: outputs are merged into `combined_scores.tsv` containing binder sequences and all
   computed metrics.

## Inputs

### Simple mode

For standard binder design against a single target structure, specifying `--input_pdb` with `--contigs`
generates a specification file automatically. This uses typical protein binder defaults: target
backbone geometry as a free-pose coordinate group, fixed target sequence, cysteines excluded from
the binder, and specified hotspots:

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method rfd4_proteina \
  --input_pdb PDL1.cif \
  --contigs "50-120, /0, A17-131" \
  --hotspot_res "A56,A115,A123" \
  --rfd4_n_designs 20
```

> **Watch out for residue numbering:** Residue numbers in `contig` and `conditions` refer to mmCIF `label_seq_id` rather than
> author numbering. PyMOL displays `auth_seq_id` unless configured with `set cif_use_auth, off`. Mol* will usually show both when hovering over a residue.

When `--contigs` has a single unnamed designed segment, the generated contig names it `BINDER`
(`"BINDER:50-120, /0, A17-131"`) and adds `C_SEQ_PROB_CYS: {0.0: [{select: "sel('*/BINDER')"}]}`
to exclude cysteines. If you name the designed segment in `--contigs` (with or without a space after
the colon, e.g. `"BINDER: 50-120, /0, A17-131"`), the pipeline preserves that name and targets it
with `C_SEQ_PROB_CYS`. Contigs with multiple designed segments are left unnamed and do not include a
cysteine exclusion.

The generated specification is saved to `<outdir>/rfd4_proteina/input/config/<design_name>.json` and can be copied
and modified for custom runs. To allow cysteines, copy that file, drop the `C_SEQ_PROB_CYS`
condition, and pass it with `--rfd4_config`.

### Contig syntax

RFD4-Proteina contig strings use a comma-separated format:

| Token | Meaning |
|-------|---------|
| `/0` | Chainbreak: terminates current chain and starts a new chain |
| `A17-131` | Preserved segment: retained from input structure with original chain and residue numbering |
| `50-120` | Expandable segment: variable-length segment sampled by the model |
| `E1:2-20` | Named expandable segment: can be targeted by `conditions:` |

Tokens between chainbreaks define a single output chain. A chain containing a preserved segment
inherits that segment's chain ID; a chain without preserved segments is designated as the binder
and receives the first available unused letter. For `"50-120, /0, A17-131"`, this produces target `A`
and binder `B`.

Chain IDs are derived this way in both modes: from `--contigs` in simple mode, and from the
`contig` field of `--rfd4_config` in config mode, supporting both multi-chain targets and
multi-chain binders (comma-separated chain lists). If different designs in a spec resolve to
inconsistent target or binder chain lists, the pipeline exits with an error. If a spec has no
`contig` field, chain IDs default to `A` and `B` with a warning. Override either with
`--rfd4_target_chain` and `--rfd4_binder_chain` (or `--refold_target_chain` and
`--refold_binder_chain` for refold scoring).

Each contig must include at least one preserved segment.

### Config mode with condition specification

For more sophisticated design requirements, you should use `--rfd4_config` with a  YAML or JSON condition specification as per the [RFD4-Proteina documentation](https://rfd4-proteina.org/latest/how-to/input_prep/yaml-json.html#). In this mode, don't include `--input_pdb`, `--contigs` and `--hotspot_res`, put these values into the config file instead.

This interface provides access to the complete conditioning vocabulary, including
hotspots, burial, hydrogen bonds, coordinate groups, pi-stacking, CATH labels, and sequence
probabilities:

```yaml
pdl1_binder:
  input: PDL1.cif                                   # relative to this file
  contig: "50-120, /0, A17-131"                     # 50-120 residue binder chain, then target
  conditions:
    C_CRDGRP: {1: [{select: "sel('A/*/*/[N,CA,C,O]')"}]}   # target backbone geometry, free pose
    C_SEQ: {true: [{select: "sel('A')"}]}                  # target sequence is fixed
    C_HOT: {true: [{select: "sel('A/*/56')"}, {select: "sel('A/*/115')"}]}   # hotspots
```

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method rfd4_proteina \
  --rfd4_config pdl1_binder.yaml \
  --rfd4_n_designs 20
```

Input structure paths are defined inside the specification file and resolve relative to its parent
directory; do not supply `--input_pdb` when using `--rfd4_config`.

> **Note:** Residue numbers in `contig` and `conditions` refer to mmCIF `label_seq_id` rather than
> author numbering. PyMOL displays `auth_seq_id` unless configured with `set cif_use_auth, off`.

## Parameters

| Flag | Default | Description |
|------|---------|-------------|
| `--rfd4_config` | | Condition specification (YAML or JSON). Mutually exclusive with `--input_pdb` |
| `--input_pdb` | | Target structure path for parameter mode |
| `--contigs` | | Contig definition string for parameter mode |
| `--hotspot_res` | | Hotspot residues (e.g. `A56,A115,A123`) for parameter mode |
| `--design_name` | `rfd4` | Prefix for generated output files |
| `--rfd4_n_designs` | `1` | Total designs to generate |
| `--rfd4_designs_per_task` | `100` | Designs generated per Nextflow task; increasing amortises model loading and compilation. Keep it an exact multiple of `--rfd4_batch_size` (see [Task size and design diversity](#task-size-and-design-diversity)) |
| `--rfd4_batch_size` | `10` | Designs processed concurrently on the GPU within a single task |
| `--rfd4_num_workers` | `0` | Dataloader worker processes (keep at 0 to avoid dataloader deadlocks) |
| `--rfd4_seed` | `0` | Base seed; task seeds derive from base seed plus task index |
| `--rfd4_nsteps` | model default (60) | Number of integration steps in sampling schedule |
| `--rfd4_recycle_strategy` | `medium/front_loaded` | Trunk recycle schedule (e.g. `thinking_medium`, `high/midpeak`) |
| `--rfd4_metrics_tags` | `ppi_refolding,hotspot_conditioning` | Inline RFD4-Proteina metrics (comma-separated); `false` disables them. Ignored with `quickstart` |
| `--rfd4_inference_experiment` | `inference_on_user_inputs` | Experiment configuration preset (`quickstart` for fast test runs) |
| `--rfd4_compile_lengths` | `true` | Set to `false` to execute trunk eagerly without `torch.compile` warm-up |
| `--rfd4_compile_cache_dir` | `<workDir>/rfd4_compile_cache` | Persistent `torch.compile` and JAX compilation caches, reused across tasks and runs; `false` disables them (see [Compilation caches](#compilation-caches)) |
| `--rfd4_partial_trajectory_fraction` | | Partial diffusion: executes only the specified final fraction of `nsteps` |
| `--rfd4_inverse_folding` | `false` | Keeps input backbone fixed and resamples sequence only |
| `--rfd4_refold_oracle` | `openfold3` | Names the `refolded/<oracle>/` subdirectory the inline refolds are published to; set `alphafold3` when AlphaFold 3 weights are mounted |
| `--rfd4_gzip_batch_cifs` | `true` | Gzip the mmCIFs under `batches/` |
| `--rfd4_filters` | | Semicolon-separated filters applied to generated designs (e.g. `rg<25`) |
| `--rfd4_extra_args` | | Additional Hydra `key=value` overrides passed to `rfd4-generate` |
| `--rfd4_metrics_config_dir` | `assets/rfd4_proteina/hydra_overrides` | Hydra config directory prepended to `rfd4-generate`'s config search path; `false` for none |
| `--rfd4_target_chain` | derived from the contigs | Target chain ID in output complex |
| `--rfd4_binder_chain` | derived | Binder chain ID in output complex |

> `--rfd4_inverse_folding` resamples the sequence of whatever `--contigs` describes, as part of a backbone-generation run, and its output is CIFs. To use RFD4-Proteina purely as a sequence designer - FASTAs, a scores table and an optional refold with RMSD and DockQ against the input - use `--method inverse_fold --inverse_fold_with rfd4_proteina` instead, documented in [Inverse Fold Workflow](inverse-fold.md).

`rfd4-generate` uses [Hydra](https://hydra.cc), so `--rfd4_extra_args` accepts `key=value` pairs
(for example, `--rfd4_extra_args "generation.args.guidance_w=1.2 precision=bf16-mixed"`).

### Task size and design diversity

When sampling from a binder length range, `rfd4-generate` samples one length per batch rather than
per design, so the number of batches (`ceil(designs_per_task / batch_size)` per task, where
`designs_per_task` sets `sampling.num_replicates`) determines how many distinct binder lengths are
tried - larger batches improve GPU throughput at the trade-off of less length diversity, while
`--rfd4_batch_size 1` samples an independent length for every design, but can be inefficient.

Each `RFD4_GENERATE` task has roughly 3.5-4 minutes of fixed startup overhead (container start,
weight loading, `torch.compile` warm-up, and OpenFold3/JAX compilation per GPU compute capability,
`batch_size`, and length bucket). Larger `--rfd4_designs_per_task` values amortise this: on an
A100-80GB with a ~450-token complex, the default 100 designs per task takes ~40-45 minutes and
gives ~25% higher throughput than 25. On preemptible or spot queues, a smaller value (e.g. `50`)
limits work lost on preemption.

Keep `--rfd4_designs_per_task` an exact multiple of `--rfd4_batch_size` (the workflow warns
otherwise): a trailing remainder batch triggers a second `torch.compile` (~45-60 s on a cold
cache). `--rfd4_batch_size` is an upper bound, so small test runs with fewer designs than the
batch size run a single short batch automatically.

### Compilation caches

`--rfd4_compile_cache_dir` stores two caches that persist across tasks and, when pointed outside
`work/`, across runs:

- `TORCH_COMPILE_CACHE_BLOB`: PyTorch's single-file Mega-Cache of the compiled trunk.
- `AF3_JAX_CACHE_DIR`: the JAX compilation cache and tokamax autotuning results for the inline
  refolding oracle.

Neither cache is scoped by GPU architecture, so the workflow separates both by compute capability
(`torch_compile_sm80.blob`, `jax_sm80/`, ...). You can share one cache directory across a
heterogeneous cluster.

The default, `<workDir>/rfd4_compile_cache`, uses shared cluster storage instead of `$HOME` to
avoid home-directory quota limits. It persists across `-resume` runs and is deleted when you
clean up `work/`. Nextflow mounts `work/` into the container automatically; a directory outside
`work/` may require a bind mount (`apptainer.runOptions`/`docker.runOptions`). Set
`--rfd4_compile_cache_dir false` to disable persistent caching.

`TORCHINDUCTOR_CACHE_DIR` stays node-local in the task directory because it writes many small
files that perform poorly on NFS or Lustre.

### Hydra config overrides

Use `--rfd4_extra_args` to override individual parameters, and `--rfd4_metrics_config_dir` to supply
whole Hydra config files without shell quoting. `--rfd4_metrics_config_dir` prepends your directory
to `rfd4-generate`'s config search path using RFD4-Proteina's `configs/` layout (for example,
`metrics/pass_criteria/all_pass_criteria.yaml` for pass thresholds or
`metrics/custom_metrics/all_custom_metrics.yaml` to add or adjust metrics).

Hydra uses the first matching file on the search path, so an override file only takes effect if the
container does not already include one with the same group and name. Put metric changes in
`all_custom_metrics.yaml`: RFD4-Proteina's `metrics/all_metrics.yaml` ends its defaults list with
`optional custom_metrics: all_custom_metrics` and has no built-in file at that path, so Hydra loads
yours from the search path and merges it last. Set the `# @package` header on the first line to
specify the target config namespace and override metrics defined in earlier groups.

The default directory, [`assets/rfd4_proteina/hydra_overrides`](https://github.com/australian-protein-design-initiative/nf-binder-design/tree/main/assets/rfd4_proteina/hydra_overrides),
includes one fix. `refolded_target_aligned_binder_rmsd` and
`refolded_target_backbone_aligned_binder_rmsd` superimpose on target atoms selected with
`sa_mask('C_CRD')`, whereas a target conditioned with `C_CRDGRP` (the default in this pipeline and
the RFD4-Proteina PPI cookbook) is flagged `C_INTCRD`. Without this override, the mask is empty,
the two RMSDs are omitted, and both `rfd4_ppi_all_metrics_present` and `rfd4_ppi_pass` are `0` for
every design. The override selects either condition, matching `oracle_ppi` in the container's
`metrics/refolding_oracles/af3.yaml`. Pass `--rfd4_metrics_config_dir false` to use the container's
configs unchanged.

### Refold validation

RFD4-Proteina's inline metrics run by default (`--rfd4_metrics_tags
ppi_refolding,hotspot_conditioning`) using the OpenFold3 weights in the container; set
`--rfd4_metrics_tags false` to disable them. The
[full tag list](https://rfd4-proteina.org/latest/how-to/refolding.html) includes tags for other
design tasks (`antibody`, `dna_refolding`, `sm_binder_refolding`, `motif_scaffold_refolding`, and
others). Metrics without a matching tag in `--rfd4_metrics_tags` are not computed.

Per-design values are merged into `combined_scores.tsv` with an `rfd4_` prefix and dots replaced by
underscores (for example, `rfd4_oracle_ppi_overall_iptm`, `rfd4_oracle_ppi_plddt_coi`,
`rfd4_hotspot_obedience_hotspot_obedience`, `rfd4_refolded_backbone_rmsd_rmsd`, and
`rfd4_ppi_pass`). Repeated Hydra configuration columns from `per_example_metrics.csv` are dropped.
`rfd4_oracle_ppi_refolded_structure_path` and `rfd4_oracle_ppi_confidence_json_path` are rewritten
to point to `batches/batch<n>/` relative to `<outdir>/rfd4_proteina/`. Although `ppi_refolding`
runs OpenFold3, its internal filenames use the `af3_ppi` prefix.

A copy of each refolded structure is also published to
`<outdir>/rfd4_proteina/refolded/<oracle>/`, copied out of the per-batch directories and
prefixed with the design ID to avoid name collisions. `<oracle>` names the weights used:
`--rfd4_refold_oracle` defaults to `openfold3` (matching the container's bundled weights); set it
to `alphafold3` when mounting AlphaFold 3 weights at runtime. These copies remain uncompressed;
the mmCIFs under `batches/` are gzipped by default (`--rfd4_gzip_batch_cifs false` disables
compression), and the `rfd4_oracle_*_path` columns in `combined_scores.tsv` include the matching
`.gz` suffix.

#### Apo refolding (optional)

Adding `apo_refolding` to `--rfd4_metrics_tags` refolds the designed chain alone without the target:

```bash
--rfd4_metrics_tags ppi_refolding,apo_refolding,hotspot_conditioning
```

This checks whether the binder retains its designed fold without the target interface. Confidence
metrics are recorded in `rfd4_oracle_apo_apo_overall_plddt` and
`rfd4_oracle_apo_apo_overall_ptm`.

Rank designs on `rfd4_refolded_apo_holo_rmsd_apo_rmsd`, which measures the backbone RMSD between
the apo refold and the complex refold. A low value indicates a pre-organised binder; a high value
indicates that the binder only adopts the designed conformation when bound to the target.

Because this RMSD compares both predictions, pair `apo_refolding` with a complex refolding tag such
as `ppi_refolding`. Running `--rfd4_metrics_tags apo_refolding` alone still computes apo confidence
metrics, but omits the apo/holo RMSD. `rfd4_ppi_pass` does not include an apo threshold and is
unchanged.

`apo_refolding` is disabled by default because it adds a second refold for every generated design
(including those that fail `rfd4_ppi_pass`), and `--refold_with` already performs monomer refolding
on the subset selected by `--refold_filter`, `--refold_sort_by`, and `--refold_max` via
`--refold_binder_monomer` (default `true`, reporting `<tool>_monomer_vs_complex_rmsd_all` and
`<tool>_monomer_vs_design_rmsd_all`). Enable `apo_refolding` when you run RFD4-Proteina's inline
metrics without a `--refold_with` stage.

Running `apo_refolding` offline with `rfd4-evaluate` on only passing designs is not currently
reliable: `rfd4-evaluate` parses structures without conditioning annotations, so chain selection
falls back to a heuristic that can misidentify the binder as the target and refold the wrong chain
with only a warning.

Designs are additionally
validated downstream: each generated binder sequence is re-folded against its target structure using
independent prediction engines to score interface metrics and pose accuracy.

See [Refold Scoring](../subworkflows/refold.md) for shared options:

```bash
  --refold_with boltz,chai1,openfold3 \
  --refold_max 50 \
  --refold_use_msa_server
```

Candidate selection uses `--refold_filter`, `--refold_sort_by`, and `--refold_max`. Filters and
sort keys evaluate against the inline RFD4-Proteina metrics recorded for each design
(`rfd4_ppi_pass`, `rfd4_oracle_ppi_overall_iptm`, and other columns enabled by
`--rfd4_metrics_tags`), plus any structural metrics computed by `--rfd4_filters` (`rg` and
scripts in `bin/filters.d/`). To refold only designs that passed RFD4-Proteina's inline refold
check:

```bash
  --refold_filter 'rfd4_ppi_pass>=1' \
  --refold_sort_by='-rfd4_oracle_ppi_overall_iptm' \
  --refold_max 50
```

Format `--refold_sort_by` with an equals sign (as above) to prevent Nextflow from interpreting
leading hyphens as CLI flags. With `--rfd4_metrics_tags false` there are no inline metrics, so
only `--rfd4_filters` metrics and `--refold_max` apply. Selection decisions are recorded in
`refold/refold_selection.tsv`.

Supported engines include `af2`, `af2_mono`, `boltz`, `rf3`, `protenix`, `af3`, `openfold3`,
`chai1`, `esmfold2`, and `esmfold2_fast`. Each engine appends standard columns to `combined_scores.tsv`:

| Column | Description |
|--------|-------------|
| `<tool>_iptm_max`, `<tool>_ipsae_max`, `<tool>_plddt_max`, ... | Prediction confidence metrics, per `--refold_metrics` |
| `<tool>_target_aligned_binder_rmsd_all` | Binder RMSD relative to the designed pose after superimposing on the target |
| `<tool>_complex_rmsd_all` | Whole-complex RMSD relative to the design |
| `<tool>_monomer_vs_design_rmsd_all` | Binder monomer RMSD against designed conformation |
| `<tool>_monomer_vs_complex_rmsd_all` | Binder monomer RMSD against binder in refolded complex |
| `<tool>_interface_dG`, `<tool>_interface_dSASA`, ... | BindCraft interface metrics evaluated on refolded complex |
| `<tool>_selected_batch`, `<tool>_selected_model` | Sample identifier for reported structural and interface metrics |
| `consensus_z`, `n_tools` | Cross-engine consensus z-score and count of contributing tools |

#### Sample generation and aggregation

By default, refolding runs `--refold_n_predictions 5` structures per design per engine as 5
independent seeds (42, 43, ...) of one sample each, instead of one job of 5 samples. Engines that
accept a seed list (`esmfold2`, `esmfold2_fast`, `openfold3`, `protenix`, `af3`) run those seeds in
a single job to load weights once while keeping seeds independent. Engines that batch samples
internally share trunk computation across samples, meaning multiple samples from one seed differ
only in diffusion noise, whereas multiple seeds evaluate independent trajectories. Running separate
seeds incurs additional model loading overhead (roughly 45 seconds per load for Boltz on a GB10).

Control per-engine batching behaviour via `--refold_<engine>_batch_size` (and `--refold_protenix_batch_size`).
For example, `--refold_n_predictions 6 --refold_boltz_batch_size 3` runs 2 seeds with 3 samples each.

Engines that support multi-seed execution within a single task (`esmfold2`, `esmfold2_fast`, `openfold3`,
`protenix`, and `af3` via `--refold_af3_seeds`) execute all seeds in one invocation to minimize loading
overhead. Boltz and RF3 execute one task per seed. Disable grouping across all engines with
`--refold_fold_seed_list false`.

Metrics in `combined_scores.tsv` are aggregated across samples:

| Group | Aggregation method | Description |
|-------|--------------------|-------------|
| Confidence (`_max`, `_mean`, `n`) | Direct summary aggregates | `iptm_max` reports maximum sample score; `iptm_mean` reports average |
| Structural and interface metrics | `--refold_structure_stat` (default: `selected`) | Extracted from the top-ranked sample based on `--refold_consensus_metric` (default: ipSAE) |

Structural and interface values are taken from a single representative sample so that reported
metrics correspond to a physically consistent coordinate set. Selecting on the same metric used for
confidence ranking ensures `<tool>_ipsae_max` and `<tool>_complex_rmsd_all` describe the identical
predicted structure. `<tool>_selected_batch` and `<tool>_selected_model` identify the source sample.

Unaggregated per-sample values are written to `refold_sample_scores.tsv`. Set
`--refold_structure_stat min|mean|max|first` to apply a single operator across all structural columns.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--refold_with` | none | Comma-separated list of prediction engines |
| `--refold_filter` | none | Filter expression applied to the inline `rfd4_*` metrics and any `--rfd4_filters` scores |
| `--refold_sort_by` | none | Metric used to rank candidates before applying `--refold_max` |
| `--refold_max` | all | Maximum designs to refold |
| `--refold_n_predictions` | `5` | Generated structures per design per engine |
| `--refold_fold_seed_list` | `true` | Passes full seed list to engines supporting multi-seed invocation |
| `--refold_metrics` | `iptm_max,iptm_mean,iptm_binder_max,iptm_binder_mean,ipsae_max,ipsae_mean,ipsae2_max,ipsae2_mean,plddt_max,plddt_mean,ptm_max,pae_mean,n` | Summary metrics included in `combined_scores.tsv` |
| `--refold_structure_stat` | `selected` | Structural metric aggregation method |
| `--refold_binder_monomer` | `true` | Generates isolated binder predictions |
| `--refold_monomer_single_sequence` | `true` | Folds isolated binders without MSA generation |
| `--refold_interface_scoring` | `true` | Calculates BindCraft interface metrics on refolded complexes |

Fold stack options match those in `--method fold` and `--method fold_pulldown`, with the
`--refold_` prefix required here (`--refold_n_predictions`, `--refold_msa_method`,
`--refold_create_target_msa`, `--refold_use_msa_server`, `--refold_templates`, etc.).
Unprefixed spellings are not read in design workflows and fail the run naming the `--refold_`
flag to use.

RosettaFold3 parameters for refolding use dedicated prefixes to avoid collision with generation-time
parameters: `--refold_rf3_ckpt_path`, `--refold_rf3_num_steps`, `--refold_rf3_n_recycles`,
`--refold_rf3_batch_size`, `--refold_rf3_early_stopping_plddt_threshold`, and `--refold_rf3_seed`.

The subworkflow is implemented in `subworkflows/local/refold.nf`, accepting input tuples of
`tuple(meta, structure, scores)`. Shared defaults are defined in `conf/refold.config` and
`conf/refold_fold_stack.config`.

FoldSeek structural similarity search is enabled with `--do_foldseek` (see the
[FoldSeek subworkflow](../subworkflows/foldseek.md)).

## Outputs

| Path | Contents |
|------|----------|
| `<outdir>/rfd4_proteina/input/config/<design_name>.json` | Generated condition spec (parameter mode) |
| `<outdir>/rfd4_proteina/input/prepared/` | Input structure converted to mmCIF |
| `<outdir>/rfd4_proteina/designs/` | Generated complex structures (one mmCIF per design) |
| `<outdir>/rfd4_proteina/designs/rfd4_designs_batch*.tsv` | Design identifier, source example, and seed per batch |
| `<outdir>/rfd4_proteina/batches/batch<n>/` | Raw `rfd4-generate` run directory for each batch: inference metrics, and each sample's generated structure with the inline refold and its confidences. The mmCIFs here are gzipped unless `--rfd4_gzip_batch_cifs false` |
| `<outdir>/rfd4_proteina/refolded/<oracle>/` | The inline refolded structures, flattened out of the batch directories and batch-prefixed (`<design_name>_<uid>_b<task>_<example>_af3_ppi_refolded.cif`). `<oracle>` is `--rfd4_refold_oracle` (`openfold3` by default) |
| `<outdir>/rfd4_proteina/combined_scores.tsv` | Consolidated table of binder sequences and all computed metrics |
| `<outdir>/rfd4_proteina/binders.fasta` | Generated binder sequences in FASTA format |
| `<outdir>/rfd4_proteina/filter/` | Filter scores and accepted/rejected design lists (with `--rfd4_filters`) |
| `<outdir>/rfd4_proteina/refold/` | Refolded structures (`predictions/complex/`, `predictions/monomer/`), folding spec (`input/refold_spec.json`), per-engine scores, and interface tables (with `--refold_with`) |
| `<outdir>/rfd4_proteina/refold/refold_sample_scores.tsv` | Unaggregated per-sample scores for all refold evaluations |
| `<outdir>/rfd4_proteina/refold/refold_selection.tsv` | Candidate selection records including verdicts, ranks, and metric values |

Output structure filenames follow the pattern `<design_name>_<uid>_b<task>_<example>_<replicate>.cif`.

## Running on arm64

The `rfd4-proteina` container is built for `linux/arm64` (compatible with NVIDIA DGX Spark GB10 systems).

Because other pipeline images target `linux/amd64`, executing them on an arm64 host requires
`conf/platforms/arm64.config`, which maps tasks to arm64-compatible container builds:

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  -c conf/platforms/arm64.config \
  -c nextflow.docker.config \
  --method rfd4_proteina --rfd4_config pdl1_binder.yaml
```

The `conf/platforms/arm64.config` file supports `nf-binder-design-utils`, Boltz-2, ESMFold2,
OpenFold3, RF3, Protenix, BindCraft, and FoldSeek. Current arm64 platform limitations:

- FoldSeek runs in CPU mode because upstream GPU binaries are compiled for x86_64 only.
- Supported refold engines on arm64: `boltz`, `esmfold2`, `esmfold2_fast`, `rf3`, `protenix`, and
  `openfold3`. AF2, AF3, and Chai-1 do not currently provide arm64 container images.

!!! note "RF3 on GB10 requires the `-ngc2606` container image"
    `rc-foundry:0.2.0_arm64-weights` is compiled against CUDA 12.8; its nvrtc compiler does not
    target `sm_121`. PyTorch's jiterator compiles `erfinv` for the host architecture, causing RF3 to
    fail with `nvrtc: error: invalid value for --gpu-architecture (-arch)`. The configuration points
    to `0.2.0_arm64-weights-ngc2606`, built on CUDA 13.3, resolving this issue.

!!! note "Protenix on GB10 requires the dedicated arm64 image"
    Protenix uses a fused layer-norm CUDA extension built for `sm_70` through `sm_100`. On GB10 systems
    (`sm_121`), inference fails at layer normalization with `no kernel image is available for execution on the device`.
    The arm64 container image compiles support for `sm_120` and `sm_121`.

On amd64 clusters, all pipeline steps execute using default configurations without these options.

## Troubleshooting

- Execution hangs before sampling with GPU idle: `rfd4-generate` can deadlock on its dataloader
  when multiprocessing workers are active. Keep `--rfd4_num_workers 0`.
- Slow initial task execution: `torch.compile` warms up the model trunk during the first run.
  This compilation occurs once per execution; for rapid testing, specify `--rfd4_compile_lengths false`
  and `--rfd4_inference_experiment quickstart`.
- Tasks recompile for 1-2 minutes on every run: check that `--rfd4_designs_per_task` divides
  evenly by `--rfd4_batch_size`, and that `--rfd4_compile_cache_dir` is writable from the compute
  nodes. See [Task size and design diversity](#task-size-and-design-diversity) and [Compilation caches](#compilation-caches).
- `rfd4_ppi_pass` is `0` for every design and target-aligned binder RMSDs are missing: the
  container's align masks do not match `C_CRDGRP`-conditioned targets. Verify that the default
  `--rfd4_metrics_config_dir` overlay is enabled (see [Hydra config overrides](#hydra-config-overrides)).
- Out of memory: decrease `--rfd4_batch_size` to 1. Memory consumption scales with total sequence
  length across both target and binder chains.
