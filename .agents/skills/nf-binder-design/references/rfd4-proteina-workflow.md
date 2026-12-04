# RFD4-Proteina Workflow - Full Reference

## Overview

`--method rfd4_proteina` designs binders with [RFD4-Proteina](https://github.com/RosettaCommons/RFD4-Proteina), the flow-matching model from the Baker Lab and NVIDIA GenAIR.

**Pipeline**: `rfd4-generate` → (optional) structural filters → (optional) refold scoring → (optional) FoldSeek → `combined_scores.tsv`.

The difference from `rfd3` that matters for everything downstream: RFD4-Proteina co-designs sequence and structure in one pass, so there is **no inverse-folding step and no cofold of its own**. Each design comes out with both a backbone and a binder sequence, and nothing has scored the pair. Validation is entirely the refold's job.

Inline metrics (`ppi_refolding`, `hotspot_conditioning`) run by default via the OpenFold3 weights baked into the container; `--rfd4_metrics_tags false` switches them off (`~metrics`). They are ignored with `--rfd4_inference_experiment quickstart`. Their per-design values are merged into `combined_scores.tsv` prefixed `rfd4_`, with dots replaced by underscores (`rfd4_oracle_ppi_overall_iptm`, `rfd4_hotspot_obedience_hotspot_obedience`, `rfd4_ppi_pass`); the join is done in `bin/rfd4_proteina/collect_rfd4_designs.py`, inside the task, because rfd4-generate's example ids repeat across batches. `--rfd4_filters` only sees structural metrics, but `--refold_filter` sees these: the workflow joins the per-batch design table into the scores `SELECT_FOR_REFOLD` gates on, so `--refold_filter 'rfd4_ppi_pass>=1'` works.

`apo_refolding` is supported but not in the default tag list -- it is a second refold for every design, including those that fail `rfd4_ppi_pass`, and `REFOLD` already covers the same ground with `--refold_binder_monomer` (default `true`, giving `<tool>_monomer_vs_complex_rmsd_all`) on the selected subset. Use it when running the inline metrics without a `--refold_with` stage. Added to the tag list it refolds the designed chain alone (`rfd4_oracle_apo_apo_*`), and its apo/holo backbone RMSD `rfd4_refolded_apo_holo_rmsd_apo_rmsd` exists only because `ppi_refolding` supplies the untransformed refold it compares against -- that column drops silently if `ppi_refolding` is removed from the tag list. Do not try to move it to an offline `rfd4-evaluate` pass over selected designs: `rfd4-evaluate` parses with `STANDARD_ANNOTATIONS_ONLY`, so `ApoOnlyTransform` loses the conditioning annotations its chain-of-interest heuristic ranks on, ties every chain, and takes the first in sorted order (the target) with a warning rather than an error.

## Inputs

Two mutually exclusive modes.

**Condition specification (`--rfd4_config`)** - a YAML or JSON file in RFD4-Proteina's [condition format](https://rfd4-proteina.org/latest/reference/yaml-json.html). This is the full conditioning vocabulary: hotspots, burial, hydrogen bonds, coordinate groups, pi-stacking, CATH labels, sequence probabilities.

```yaml
pdl1_binder:
  input: PDL1.cif                                   # relative to this file
  contig: "50-120, /0, A17-131"                     # binder chain, then target
  conditions:
    C_CRDGRP: {1: [{select: "sel('A/*/*/[N,CA,C,O]')"}]}   # target backbone, free pose
    C_SEQ: {true: [{select: "sel('A')"}]}                  # target sequence fixed
    C_HOT: {true: [{select: "sel('A/*/56')"}, {select: "sel('A/*/115')"}]}
```

Structure paths inside the spec resolve relative to the spec file's own directory. Do not pass `--input_pdb` as well.

**Parameter mode (`--input_pdb` + `--contigs`)** - generates a spec automatically with standard binder defaults (target backbone as a free-pose coordinate group, fixed target sequence, no cysteines in the binder, hotspots as given). The generated spec is written to `<outdir>/rfd4_proteina/input/config/<design_name>.json`, so it can be copied and hand-edited as the starting point for a condition-spec run.

The designed segment is named `BINDER` in the generated contig, so the cysteine exclusion can select it:

```yaml
  contig: "BINDER:50-120, /0, A17-131"
  conditions:
    C_SEQ_PROB_CYS: {0.0: [{select: "sel('*/BINDER')"}]}
```

`--contigs` may carry the name itself, with or without a space after the colon (`"BINDER: 50-120, /0, A17-131"`); the name given is kept and the cysteine exclusion selects it. A contig with more than one designed segment is left unnamed and gets no cysteine exclusion, since the name would be ambiguous. To allow cysteines, copy the generated spec, drop `C_SEQ_PROB_CYS`, and rerun with `--rfd4_config`.

**Residue numbering gotcha.** Residue numbers in `contig` and `conditions` are mmCIF `label_seq_id`, **not** author numbering. PyMOL shows `auth_seq_id` unless you `set cif_use_auth, off`. This is the most likely reason a hotspot lands on the wrong residue.

### Contig syntax

Comma-separated, and not the same syntax as `rfd` or `rfd3`:

| Token | Meaning |
|-------|---------|
| `/0` | Chainbreak: ends the current chain, starts a new one |
| `A17-131` | Preserved segment: kept from the input with its chain and residue numbering |
| `50-120` | Expandable segment: variable length, sampled by the model |
| `E1:2-20` | Named expandable segment, so `conditions:` can target it |

Tokens between chainbreaks make one output chain. A chain holding a preserved segment inherits that segment's chain ID; a chain with no preserved segment is the binder and takes the first unused letter. So `"50-120, /0, A17-131"` gives target `A` and binder `B`. Naming a segment does not change this: `BINDER:` is a segment name, not a chain ID, and the binder chain is still `B`. Override with `--rfd4_target_chain` / `--rfd4_binder_chain`. Every contig needs at least one preserved segment.

The pipeline derives the pair the same way in both modes: from `--contigs`, or by parsing the `--rfd4_config` spec (Nextflow bundles snakeyaml, so YAML is readable on the head node) and reading each design's `contig`, with `global_args.contig` as the shared default. Designs that resolve to different pairs stop the run - one pair is read for the whole run, so letting the first design decide is how the filter metrics come back blank. A spec with no contig warns and falls back to A/B. Note a preserved segment naming a chain that is not in the input structure is an error in rfd4-generate, not a designed chain, so the derivation never needs to open the input.

## Parameters

| Flag | Default | Description |
|------|---------|-------------|
| `--rfd4_config` | — | Condition spec (YAML or JSON). Mutually exclusive with `--input_pdb` |
| `--input_pdb` | — | Target structure, parameter mode |
| `--contigs` | — | Contig string, parameter mode |
| `--hotspot_res` | — | Hotspots for parameter mode, eg `A56,A115,A123` |
| `--design_name` | `rfd4` | Prefix for generated output files |
| `--rfd4_n_designs` | 1 | Total designs to generate |
| `--rfd4_designs_per_task` | 100 | Designs per Nextflow task; amortises model loading and compilation. Keep an exact multiple of `--rfd4_batch_size`, else a remainder batch costs a second `torch.compile` per task. Use 50 on preemptible/IRQ queues |
| `--rfd4_batch_size` | 10 | Designs concurrent on the GPU within a task |
| `--rfd4_num_workers` | 0 | Dataloader workers. **Keep at 0** - see Troubleshooting |
| `--rfd4_seed` | 0 | Base seed; task seeds are base + task index |
| `--rfd4_nsteps` | 60 (model default) | Integration steps in the sampling schedule |
| `--rfd4_recycle_strategy` | `medium/front_loaded` | Trunk recycle schedule, eg `thinking_medium`, `high/midpeak` |
| `--rfd4_metrics_tags` | `ppi_refolding,apo_refolding,hotspot_conditioning` | Inline metrics, comma-separated; `false` disables; ignored with `quickstart` |
| `--rfd4_inference_experiment` | `inference_on_user_inputs` | Preset; `quickstart` for fast test runs |
| `--rfd4_compile_lengths` | `true` | `false` runs the trunk eagerly, skipping `torch.compile` warm-up |
| `--rfd4_compile_cache_dir` | `<workDir>/rfd4_compile_cache` | Persistent `TORCH_COMPILE_CACHE_BLOB` and `AF3_JAX_CACHE_DIR`, scoped per GPU compute capability; `false` disables |
| `--rfd4_partial_trajectory_fraction` | — | Partial diffusion: run only this final fraction of `nsteps` |
| `--rfd4_inverse_folding` | `false` | Hold the input backbone fixed, resample sequence only |
| `--rfd4_filters` | — | Semicolon-separated filters on generated designs, eg `rg<25` |
| `--rfd4_extra_args` | — | Extra Hydra `key=value` overrides for `rfd4-generate` |
| `--rfd4_metrics_config_dir` | `assets/rfd4_proteina/hydra_overrides` | Hydra config dir prepended to the search path; `false` for none |
| `--rfd4_target_chain` / `--rfd4_binder_chain` | derived from the contigs | Chain IDs in the output complex |

> `--rfd4_inverse_folding` resamples the sequence of whatever `--contigs` describes, as part of a backbone-generation run, and its output is CIFs. To use RFD4-Proteina purely as a sequence designer - FASTAs, a scores table and an optional refold with RMSD and DockQ against the input - use `--method inverse_fold --inverse_fold_with rfd4_proteina` instead, documented in `docs/docs/workflows/inverse-fold.md`.

`rfd4-generate` is Hydra-driven, so `--rfd4_extra_args` takes `key=value` pairs: `--rfd4_extra_args "generation.args.guidance_w=1.2 precision=bf16-mixed"`.

Whole config files go through `--rfd4_metrics_config_dir`, staged onto `hydra.searchpath`. Hydra takes the first match on the search path, so a file only applies if the container ships none by that group and name; `metrics/custom_metrics/all_custom_metrics.yaml` always applies, because upstream's `metrics/all_metrics.yaml` ends its defaults list with `optional custom_metrics: all_custom_metrics` and ships no such file, and a `# @package` header on its first line decides which node its keys merge into. The default overlay uses that to make `refolded_target_aligned_binder_rmsd` and `refolded_target_backbone_aligned_binder_rmsd` align on `(sa_mask('C_CRD') | sa_mask('C_INTCRD'))`: a `C_CRDGRP`-conditioned target is flagged `C_INTCRD`, so upstream's `C_CRD`-only mask selects nothing and both RMSDs go missing, taking `rfd4_ppi_all_metrics_present` and `rfd4_ppi_pass` to 0.

## Refold Scoring

The shared refold step, with the same `--refold_with` / `--refold_filter` / `--refold_sort_by` / `--refold_max` as every other workflow. See the refold scoring section of `SKILL.md`.

```bash
  --refold_with boltz,chai1,openfold3 \
  --refold_max 50 \
  --refold_use_msa_server
```

**Selection is the one place rfd4_proteina differs.** There is no cofold step to gate on, so the scores `--refold_filter` and `--refold_sort_by` read are assembled in the workflow: the per-batch design table (`RFD4_GENERATE.out.design_table`, `splitCsv`'d and keyed on its `id` column, which is the structure filename without its `.cif*` extension) gives the inline `rfd4_*` metrics, and `RFD4_FILTER_DESIGNS.out.scores` adds the structural ones when `--rfd4_filters` is set. So `--refold_filter 'rfd4_ppi_pass>=1'` and `--refold_sort_by='-rfd4_oracle_ppi_overall_iptm'` both work with no `--rfd4_filters`. The table is read there rather than from the collected `rfd4_designs.tsv`, which is assembled after refolding. With `--rfd4_metrics_tags false` the table carries only `id`/`filename`/`example_id`/`batch`/`seed`, so a filter naming an `rfd4_*` metric fails with the available columns named. Write the sort with an `=`: `--refold_sort_by='rg'`.

Selection verdicts land in `rfd4_proteina/refold/refold_selection.tsv`.

See `fold-stack.md` for how `--refold_n_predictions`, the per-engine batch sizes and the seeds interact.

RF3 used as a refold engine takes `--refold_rf3_*` names (`--refold_rf3_ckpt_path`, `--refold_rf3_num_steps`, `--refold_rf3_n_recycles`, `--refold_rf3_batch_size`, `--refold_rf3_early_stopping_plddt_threshold`, `--refold_rf3_seed`), kept distinct from the generation-time `--rf3_*` set.

## Outputs

| Path | Contents |
|------|----------|
| `rfd4_proteina/combined_scores.tsv` | Binder sequences and every computed metric |
| `rfd4_proteina/designs/` | Generated complexes, one mmCIF per design |
| `rfd4_proteina/designs/rfd4_designs_batch*.tsv` | Design id, source example and seed per batch |
| `rfd4_proteina/batches/batch<n>/` | Raw `rfd4-generate` run dir per batch: inference metrics, each sample's generated structure, inline refold and confidences |
| `rfd4_proteina/input/config/<design_name>.json` | Generated condition spec (parameter mode) |
| `rfd4_proteina/input/prepared/` | Input structure converted to mmCIF |
| `rfd4_proteina/binders.fasta` | Generated binder sequences |
| `rfd4_proteina/filter/` | Filter scores and accept/reject lists (with `--rfd4_filters`) |
| `rfd4_proteina/refold/` | Refold structures, per-engine scores, interface tables (with `--refold_with`) |

Structure filenames are `<design_name>_<uid>_b<task>_<example>_<replicate>.cif`.

## arm64 / GB10

The `rfd4-proteina` container is built for `linux/arm64` and is the only generator that runs on NVIDIA DGX Spark GB10. Other pipeline images are amd64, so on an arm64 host add `conf/platforms/arm64.config`, which remaps tasks to arm64 builds:

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  -c conf/platforms/arm64.config \
  -c nextflow.docker.config \
  --method rfd4_proteina --rfd4_config pdl1_binder.yaml
```

Covered on arm64: nf-binder-design-utils, Boltz-2, ESMFold2, RF3, Protenix, BindCraft, FoldSeek. Limits:

- FoldSeek runs CPU-only; upstream GPU binaries are x86_64.
- Refold engines available: `boltz`, `esmfold2`, `esmfold2_fast`, `rf3`, `protenix`. AF2, AF3, Chai-1 and OpenFold3 have no arm64 images.
- RF3 on GB10 needs the `-ngc2606` image. `rc-foundry:0.2.0_arm64-weights` is built on CUDA 12.8, whose nvrtc cannot target `sm_121`, and PyTorch's jiterator compiles `erfinv` for the host arch, so RF3 dies with `nvrtc: error: invalid value for --gpu-architecture (-arch)`. The config already points at the CUDA 13.3 rebuild.
- Protenix on GB10 needs the dedicated arm64 image: its fused layer-norm extension is built for `sm_70`-`sm_100`, so on `sm_121` inference fails with `no kernel image is available for execution on the device`. The arm64 image adds `sm_120`/`sm_121`.

On amd64 clusters none of this applies.

## Troubleshooting

- **Hangs before sampling, GPU idle.** `rfd4-generate` deadlocks on its dataloader when multiprocessing workers are on. Keep `--rfd4_num_workers 0`.
- **First task very slow.** `torch.compile` warms the trunk once per execution. For quick tests, `--rfd4_compile_lengths false --rfd4_inference_experiment quickstart`.
- **Out of memory.** Drop `--rfd4_batch_size` to 1. Memory scales with total sequence length across target and binder.
- **Hotspot appears to be on the wrong residue.** Contig and condition numbering is `label_seq_id`, not author numbering.
