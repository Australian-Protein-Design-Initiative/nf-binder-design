# Fold Stack: Seeds, Samples and Batch Sizes

The same fold stack runs behind `--method fold`, `--method fold_pulldown` and the shared `--refold_with` step of `rfd`, `rfd_partial`, `rfd3`, `rfd4_proteina`, `bindcraft`, and `germinal` (`inverse_fold` uses its own fold path, and `bc2`/`boltzgen` reject `--refold_with` until wired). How many structures it produces per input, how they are split into jobs, and which seed each job gets, are controlled the same way in all three. The defaults are **not** the same, and the parameter *names* differ between the refold and the standalone methods. Both catch people out.

## The model

Three things, in this order:

1. `--n_predictions` (`--refold_n_predictions` in a design workflow, where the unprefixed name is not read) - how many structures per input per engine, in total.
2. `--<engine>_batch_size` - how many of those go in one job. The stack splits `n_predictions` into `ceil(n_predictions / batch_size)` jobs.
3. The base seed - job *i* runs with `seed + i`.

So `--n_predictions 6 --boltz_batch_size 3` is 2 jobs, seeds `base` and `base+1`, 3 samples each.

**Samples in one job are not independent.** Engines that batch samples share one trunk and recycling pass across the batch, so N samples from one seed differ only in the diffusion noise drawn afterwards. N separate seeds re-run the whole prediction. More seeds is more sampling diversity; a bigger batch is cheaper. The trade-off is model loading, paid once per job - roughly 45 s per Boltz load on a GB10.

## Defaults differ between the three entry points

| | `--refold_with` | `--method fold_pulldown` | `--method fold` |
|---|---|---|---|
| `--n_predictions` / `--refold_n_predictions` | **5** (`conf/refold_fold_stack.config`) | **5** (`conf/fold_pulldown.config`) | **unset**: each engine falls back to its own default |
| `--<engine>_batch_size` | **1**, so 5 predictions is 5 jobs of 1 sample, each with its own seed | unset: one job of N samples | unset: one job of N samples |
| Base seeds | pinned (42, or 1 for AF3) for reproducibility | pinned for AF2, Boltz, AF3, OpenFold3, ESMFold2; unset for RF3, Protenix, Chai-1 | pinned for AF2, Boltz, AF3, OpenFold3, ESMFold2; unset for RF3, Protenix, Chai-1 |

The refold deliberately uses five model loads to get five independent seeds, because its whole job is to be an independent check. `fold` and `fold_pulldown` favour throughput: one job of N samples, which share a trunk pass. With `--n_predictions` unset in `fold`, Boltz, RF3, Protenix, AF3, OpenFold3, Chai-1 and ESMFold2 each emit 5 diffusion samples from a single job (Boltz is raised from its native 1 for parity across engines), and AF2 does one run keeping per `--af2_keep_models` (default `best`, so one structure).

Set `--n_predictions N` to pin every diffusion engine to exactly N, split by that engine's `--*_batch_size`. Leave `--*_batch_size` unset and you get one job of N.

**AF2 does not follow the model above.** It produces its 5 trained models per execution regardless of `--n_predictions`; `--af2_keep_models` decides how many executions are needed (`best` keeps the top model per run, so N runs; `all` keeps all 5, so `ceil(N/5)` runs).

## Parameter names: the `refold_` prefix rule

`modules/local/fold/common/fold_params.nf` holds one rule:

**Where a `refold_`-prefixed copy of a flag is declared, that prefixed name is the only one the refold reads** - including when it is left at a falsy default. Where no prefixed copy is declared, the plain name is read.

In a design workflow every fold-stack flag has a prefixed copy and no unprefixed one (`conf/refold_fold_stack.config`), so the whole stack is `--refold_*`:

- MSAs and templates: `--refold_n_predictions`, `--refold_msa_method`, `--refold_create_target_msa`, `--refold_create_binder_msa`, `--refold_target_msa`, `--refold_use_msa_server`, `--refold_templates`, `--refold_msa_subsample`, `--refold_msa_subsample_include_full`.
- AF2 prediction behaviour: `--refold_af2_model_preset`, `--refold_af2_db_preset`, `--refold_af2_max_template_date`, `--refold_af2_random_seed`, `--refold_af2_num_predictions_per_model`, `--refold_af2_keep_models`, `--refold_af2_no_relax`, `--refold_af2_publish_pkl`, `--refold_af2_monomer_model_preset`, `--refold_af2_chain_break_offset`.
- Templates: `--refold_templates`, `--refold_binder_templates`, `--refold_template_min_identity`, `--refold_template_min_coverage`, `--refold_template_min_aligned`, `--refold_template_max_per_chain`, `--refold_boltz_template_force`, `--refold_boltz_template_threshold`.
- Per-engine: `--refold_boltz_batch_size`, `--refold_boltz_seed`, `--refold_boltz_recycling`, `--refold_boltz_sampling_steps`, `--refold_rf3_*` (`ckpt_path`, `num_steps`, `n_recycles`, `batch_size`, `early_stopping_plddt_threshold`, `seed`), `--refold_esmfold2_*` (`batch_size`, `seeds`, `single_sequence`, `num_loops`, `num_sampling_steps`, `msa_max_depth`), `--refold_chai1_*` (`batch_size`, `seeds`, `num_trunk_recycles`, `num_diffn_timesteps`), `--refold_openfold3_*`, `--refold_af3_*` (`batch_size`, `seeds`, `num_recycles`, `paired_msa`, `templates`, `run_data_pipeline`), `--refold_protenix_*` (`seeds`, `cycle`, `step`, `batch_size`, `model_name`, `use_msa`, `need_atom_confidence`).
- Seeds and MSA fan-out: `--refold_fold_seed_list`, `--refold_use_remote_server`.
- Multi-entity folding spec: `--refold_bonds_from`, `--refold_target_structure`, `--refold_drop_unsupported_entities` (`--bonds_from`, `--drop_unsupported_entities` in `fold` and `fold_pulldown`). When an original mmCIF target is available, `REFOLD_SPEC` extracts the target-only spec from it (`refold_spec_source.json` records `original_target`, `replacement`, or `design`).
- Ranking and output: `--refold_consensus_metric`, `--refold_z_stat`, `--refold_z_scope`, `--refold_min_pool`, `--refold_output_rmsd_aligned`.

In `--method fold` and `--method fold_pulldown` the same flags are declared unprefixed, and no `refold_` name exists there at all, so the plain names are read. They cannot simply be moved into `conf/refold.config`, which every entrypoint includes, because the lookup decides by asking whether the prefixed name is declared: `--method fold` would then start reading the refold's values instead of its own.

**Why the rule is "declared", not "set".** A workflow's parameters are one flat namespace, and some plain names already mean something else at design time - `rfd3`'s `--rf3_batch_size` is MPNN designs per RF3 task, not samples per fold job. A fallback to the plain name would leak exactly that value into the refold. The rule used to have an alias variant for the flags with no such collision (`--templates`, `--n_predictions`, `--af2_*`, `--protenix_*`, ...), where both spellings worked; that is gone, and the one rule covers everything.

**Breaking change.** The unprefixed spellings no longer do anything in a design workflow. Passing one fails the run, naming the `--refold_` flag to use - `checkRefoldParamRenames()` in `modules/local/common/refold_select_utils.nf`, which needs no declaration to catch them: a design workflow declares none of those names, so the key is in `params` only if the run set it.

What stays unprefixed, deliberately:

- Model, database and cache locations (`--af2_db_path`, `--af2_data_dir`, the five `--af2_*_subpath`, `--af3_model_dir`, `--af3_db_dir`, `--af3_jax_cache_dir`, `--esmfold2_weights_dir`, `--openfold3_kernel_cache_dir`, `--uniref30`, `--colabfold_envdb`), plus the hardware workarounds `--af3_flash_attention`, `--esmfold2_kernel_backend` and `--boltz_num_workers`: site configuration shared with `--method fold`.
- FoldSeek (`--do_foldseek`, `--foldseek_*`): a separate design-workflow step that reads the design outputs, not the refold's.
- EnGens (`--skip_engens`, `--engens_*`): off by default and identical to its `--method fold` behaviour.

## Seeds

In `fold` / `fold_pulldown`, AF2, Boltz, AF3, OpenFold3 and ESMFold2 pin a base seed by default (batch *i* runs `seed + i`); `--rf3_seed` / `--protenix_seeds` / `--chai1_seeds` are unset and those engines draw their own, writing it into their output file names. The seed behind every structure is in the `seed` column of the fold score tables. Do not inject a fresh random seed on every invocation if you intend to `-resume`: the changed value re-runs the tasks.

AlphaFold3, OpenFold3 and ESMFold2 require a seed, so they have fixed base defaults (`--af3_seeds 1`, `--openfold3_seeds 42`, `--esmfold2_seeds 42`). `--protenix_seeds` and `--chai1_seeds` follow the same `seed + i` per-batch convention. Without `--chai1_seeds`, each Chai-1 job makes its own seed and records it in the output filenames.

## Grouping seeds into one job

`--fold_seed_list` (default `true`) hands the whole seed list to engines that can run several seeds per invocation - `esmfold2`, `esmfold2_fast`, `openfold3`, `protenix`, and `af3` via `--af3_seeds` - so they pay one model load instead of N. Boltz and RF3 run one job per seed either way. `--fold_seed_list false` disables grouping for every engine.

## Aggregating back down

Several samples per design reduce to one row per design in `combined_scores.tsv`:

- Confidence metrics get direct aggregates: `<tool>_iptm_max`, `<tool>_iptm_mean`, `<tool>_iptm_binder_max`, `<tool>_ipsae_max`, `<tool>_ipsae2_max`, `<tool>_n`, and so on, over all samples.
- Structural and interface metrics follow `--refold_structure_stat` (default `selected`): all of them are taken from the single sample ranked best by `--refold_consensus_metric` (default `ipsae`; also supports `ipsae2` and `iptm`), so they describe one physically coherent structure rather than a mix of poses. `<tool>_selected_batch` and `<tool>_selected_model` name that sample. Setting `min`, `mean`, `max` or `first` instead applies that one operator across every structural column.

`refold_sample_scores.tsv` keeps the unaggregated per-sample rows (including `seed`, `iptm_binder`, and `ipsae2`).

Cross-engine consensus (`consensus_z`, `n_tools`) is computed as in `fold_pulldown` (`bin/fold_pulldown_summarise.py`), controlled by `--consensus_metric` (`ipsae`, `ipsae2`, or `iptm`), `--z_stat` (default `max`), `--z_scope` (default `target`) and `--min_pool` (default 10) - `--refold_`-prefixed in a design workflow.

## Multi-entity folding specification

When an mmCIF input is supplied (`--method fold --input assembly.cif`, `--method fold_pulldown --targets assembly.cif`, `--method fold_pulldown --complex_structures '*.cif'` without `--targets`, or any design workflow outputting mmCIFs with `--refold_with`), non-protein entities (glycans, ligands, ions), DNA/RNA chains, modified residues, and covalent bonds are exported to an AlphaFold3-dialect JSON (`fold_spec.json` / `refold_spec.json`).

- `--bonds_from` / `--refold_bonds_from`: reference mmCIF supplying `_struct_conn` covalent bond topology when design outputs omit attachment bonds (defaults automatically to the input mmCIF in `rfd4_proteina` and `rfd3`).
- `--drop_unsupported_entities` / `--refold_drop_unsupported_entities`: opt-in to drop unsupported entities/bonds for engines that lack support instead of failing fast.

| Engine | Multi-CCD glycans | Single-CCD ligand | DNA / RNA | Modified residues | Covalent bonds | `iptm_binder` | `ipsae2` |
|---|---|---|---|---|---|---|---|
| `esmfold2`, `esmfold2_fast` | yes | yes | yes | yes | yes | yes | yes |
| `af3` | yes | yes | yes | yes | yes | yes | yes |
| `protenix` | yes | yes | yes | yes | CCD ligands only | yes | yes |
| `boltz` | yes | yes | yes | yes | CCD ligands only | yes | yes |
| `rf3` | yes | yes | yes | yes | CCD ligands only | no | yes |
| `chai1` | yes | yes | yes | yes | inter-chain only | yes | yes |
| `openfold3` | no | yes | yes | yes | no | yes | yes |
| `af2`, `af2_mono` | no | no | no | no | no | no | yes |

Per-engine entity, PTM, and covalent-bond handling is summarised in `entity_report.tsv` (`<engine>_dropped_entities` in `refold_scores.tsv` for engines with `status=partial`). Batch refold and `--complex_structures` pulldown without `--targets` fail fast if designs/complexes disagree on target sequences or non-protein/modified residue composition.

## Practical settings

- **Refold, default:** leave it alone. 5 seeds x 1 sample is the independent check the refold is for.
- **Refold, short on GPU time:** `--refold_n_predictions 3`, or raise `--refold_boltz_batch_size` to trade seed diversity for fewer model loads.
- **`fold` / `fold_pulldown`, reproducible:** set `--n_predictions` explicitly and pin every base seed; do not leave them random.
- **`fold` / `fold_pulldown`, many inputs:** leave `--*_batch_size` unset for one job of N samples per input, which is the fewest model loads, and accept that the samples share a trunk pass.
