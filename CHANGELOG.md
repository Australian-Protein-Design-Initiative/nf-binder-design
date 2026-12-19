# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- Multi-chain and multi-entity assembly folding across `--method fold`, `--method fold_pulldown`, and `--refold_with` (design refolding):
  - mmCIF inputs (`--input` in `fold`, `--targets` or mmCIF `--complex_structures` in `fold_pulldown`, and mmCIF design outputs in `REFOLD`) extract protein chains to FASTA and non-protein entities (glycans, CCD/SMILES ligands, ions, DNA/RNA, modified residues, covalent bonds) to an AlphaFold3-dialect folding spec (`fold_spec.json` / `refold_spec.json`) via `pxm gen-input` (`nf-binder-design-utils:0.1.11`), with CCD endpoint validation (`*_bond_check.json`).
  - Eight engines consume the folding spec: `esmfold2`, `esmfold2_fast`, `af3`, `protenix`, `boltz`, `rf3`, `chai1`, and `openfold3` (with `openfold3` gating out multi-CCD glycans and covalent bonds; `boltz`/`protenix`/`rf3` gating out SMILES covalent bonds; `chai1` supporting inter-chain covalent bonds and restoring CCD codes in predicted mmCIFs; `build_overlay` gating dropped bonds under `--on-unsupported`). `af2` and `af2_mono` remain protein-only.
  - `--bonds_from` / `--drop_unsupported_entities` in `fold` and `fold_pulldown`, and `--refold_bonds_from` / `--refold_target_structure` (uses the complete structure without cropping and is automatically included in `--refold_templates` for template-capable engines) / `--refold_drop_unsupported_entities` in design workflows (`--refold_bonds_from` defaults automatically to the input mmCIF in `rfd4_proteina` and `rfd3`). Startup preflight checks inspect `--refold_target_structure` (or `--input_pdb`) before design starts and fail fast on engine-unsupported entities/bonds unless `--refold_drop_unsupported_entities` is set. When an original mmCIF target is present, `REFOLD_SPEC` extracts a target-only spec restricted to the design's target assembly (recovering entities dropped upstream and recording provenance in `refold_spec_source.json`). Per-engine entity/bond handling is published to `entity_report.tsv` (plus `chai_dropped_chains.txt` for Chai-1), with per-engine `<engine>_dropped_entities` columns in `refold_scores.tsv` and fallback `refold_dropped_chains` for PDB-only runs.
  - Author-to-label chain mapping covers both polymer and non-polymer/multi-subchain entities (`normalize_spec_cif.py`), author and spec label IDs remain separate in `prepare_inputs.py`, and `build_overlay` enforces a one-to-one target protein match in both directions when role metadata is provided.
  - Batch consistency checks compare ordered non-water/non-canonical-AA residue positions, modification sites, and mmCIF `_struct_conn` covalent bond endpoints (not just residue counts), and `rfd4_proteina` rejects ambiguous multi-input default target sources. Multi-chain binders in `rfd3`/`rfd4_proteina` warn that design-level filters and sequence summaries use only the first binder chain while `REFOLD` folds all chains.
  - Multi-chain target assemblies and multi-chain designed binders supported end-to-end in `rfd4_proteina`, `rfd3`, `REFOLD` (`--refold_target_chain` / `--refold_binder_chain` accept comma-separated lists), and `fold_pulldown` (`--target_as_assembly`, comma-separated `--target_chains`).
- Unified binder-specific and provenance scoring across fold engines:
  - `iptm_binder` (`<tool>_iptm_binder_max` / `_mean`): best cross-boundary target-binder chain-pair ipTM reported by `esmfold2`, `esmfold2_fast`, `af3`, `protenix`, `openfold3`, `chai1`, and `boltz`.
  - `ipsae2` (`<tool>_ipsae2_max` / `_mean`): whole-binder-vs-whole-target ipSAE2 (`bin/fold/run_ipsae2.py`, IPSAE2 v0.1.13 in `nf-binder-design-utils:0.1.11`), computed for all engines and selectable in `--consensus_metric` / `--refold_consensus_metric`.
  - `seed` column across `fold_scores.tsv`, `<tool>_fold_scores.tsv`, `fold_pulldown_scores.tsv`, and `refold_sample_scores.tsv`.
  - DockQ, interface lDDT, and clash count (`<tool>_target_aligned_binder_dockq*`, `_interface_lddt`, `_clash_count`) via `peppr` in `bin/rmsd4all.py --dockq` (enabled by default; `--refold_dockq false` disables).
  - `<tool>_interface_ignored_residues` column naming unrecognized residues (e.g. `BMA`) skipped by PyRosetta during BindCraft interface scoring.
  - `refold/refold_sample_scores.tsv` (unaggregated per-sample scores) and `--refold_structure_stat` (default `selected`: extract structural and interface metrics from the top-ranked sample per design, recording `<tool>_selected_batch` and `<tool>_selected_model`).
- `--method fold`: multi-method structure prediction for FASTA monomers/multimers and mmCIF assemblies with `af2`, `af2_mono`, `boltz`, `rf3`, `protenix`, `af3`, `openfold3`, `chai1`, `esmfold2`, and `esmfold2_fast`, shared taxonomy-paired MSAs, optional MSA subsampling, `--templates` sequence-matched per-chain templates, AF3 Germinal-parity mode (`-profile af3_germinal_parity`), `--fold_seed_list` multi-seed batching, and EnGens clustering (plus standalone `engens.nf`).
- `--method fold_pulldown`: target × binder pulldown across all shared fold engines with within-tool z-scores, cross-engine `consensus_z`, Quarto report, `--target_msa`, `--templates`, and `--complex_structures` reference comparison (`complex_rmsd.tsv`).
- `--method rfd4_proteina`: binder design with [RFD4-Proteina](https://github.com/RosettaCommons/RFD4-Proteina) (condition-spec `--rfd4_config` or params mode, multi-chain contigs, inline `rfd4_*` metrics including optional `apo_refolding`, persistent per-GPU-arch `--rfd4_compile_cache_dir`, `--rfd4_metrics_config_dir` Hydra overrides, gzipped batch CIFs, flat `refolded/<oracle>/` outputs, structural filters, multi-engine `--refold_with`, and `--do_foldseek`).
- `--method bc2` (alias `bindcraft2`): parallel [BindCraft2](https://github.com/PacesaLab/BindCraft2) binder design supporting `--bc2_config` or flat params, binder modalities (`--bc2_modality`), composable properties, `--bc2_set`, seeded `--hotspot_subsample`, and `--do_foldseek`.
- `--method inverse_fold` and `INVERSE_FOLD` subworkflow: sequence redesign with ProteinMPNN (weight preset/noise fan-out and probability heatmaps) and/or RFD4-Proteina (`generation=inverse_folding`) with optional `--refold_with` validation.
- `--refold_target_fasta`: refold designs against an alternate target assembly (one record per target chain in `--refold_target_chain` order, shifting folding-spec bond/modification positions by subsequence offset).
- `-profile multi_gpu` for automatic local multi-GPU scheduling (`label 'gpu'` across GPU processes), GPU provenance trace (`<outdir>/logs/gpu_trace_<datestamp>.txt`), and warning when multiple GPUs are visible without `--gpu_devices`.
- `conf/platforms/arm64.config` (NVIDIA DGX Spark GB10 / aarch64 support for `rfd`, `rfd_partial`, `rfd3`, `rfd4_proteina`, `bindcraft`, FoldSeek, and refold engines `boltz`, `esmfold2`, `esmfold2_fast`, `rf3`, `protenix`, `openfold3`) and `conf/platforms/m3_synbio.config`.
- `tests/e2e/`: GPU end-to-end regression suite (`1lat_dna_multichain`, `6xng_glyco`) and `examples/6xng-rfd4-glyco/`.

### Changed
- **Breaking:** Unified multi-engine `REFOLD` subworkflow replaces Boltz-only refolding across `rfd`, `rfd_partial`, `rfd3`, `rfd4_proteina`, `bindcraft`, and `germinal` (`inverse_fold` keeps its own fold path; `bc2` and `boltzgen` reject `--refold_with` until wired). Selection uses `--refold_filter`, `--refold_sort_by` (use `--refold_sort_by='-metric'`), and `--refold_max` (recorded in `refold_selection.tsv`). Note for `rfd3`: `--refold_max` no longer implies sorting by `pair_pae_min`; pass `--refold_sort_by='pair_pae_min'` explicitly if needed.
- **Breaking:** In design workflows, all fold-stack parameters require the `--refold_` prefix (`conf/refold_fold_stack.config`), and passing unprefixed fold-stack flags fails fast with the `--refold_` name to use (`--method fold` and `--method fold_pulldown` keep unprefixed names in `conf/fold_stack_common.config`). Site/database/hardware flags, FoldSeek, and EnGens stay unprefixed. `--rf3_alignment` is renamed to `--rf3_target_msa`; `--full_refold_*` flags are replaced by `--refold_*`.
- Refold predicted structures are split into `refold/predictions/complex/` and `refold/predictions/monomer/` (with `predictions_file` relative to `refold/predictions/`); `fold` and `fold_pulldown` keep the flat `predictions/` layout.
- Refold defaults to 5 independent seeds of 1 sample (`--refold_n_predictions 5`, `--refold_<engine>_batch_size 1`); AF2 and Boltz pin default seeds (`--af2_random_seed 42`, `--boltz_seed 42`; `false` restores unpinned random seeds; `--boltz_seed 0` is now honoured).
- ESMFold2 and ESMFold2-Fast updated to ESMFold2.1 (`esmfold2.1:3.5.1_nv-cuda13_{full,fast}_weights`); `--esmfold2_kernel_backend` accepts `fused` (default), `fast`, or `none`.
- `rfd4_proteina` defaults updated to `--rfd4_designs_per_task 100` and `--rfd4_batch_size 10` (with startup warning if designs per task is not divisible by batch size when `--rfd4_compile_lengths` is enabled).
- Full Nextflow strict-syntax (v2 parser) compatibility while retaining Nextflow 24.04.3 support (`manifest.nextflowVersion = '!>=23.04.0, <27'`); `lib/` helpers moved to `modules/local/fold/common/`; `--method` must be passed on the CLI so entrypoint configs resolve cleanly.
- All `fold` / `fold_pulldown` engines honour `task.ext.args`, `--protenix_seeds` supports comma-separated lists, `extract_design_chain.py` adds `--last-chains N`, and ColabFold MSAs publish as `{sequence_id}.a3m`.
- Design workflow `--help` organized into `DESIGN`, `REFOLDING`, `STRUCTURAL NOVELTY`, and `SITE CONFIGURATION` sections.

### Removed
- `--method boltz_pulldown` (replaced by `--method fold_pulldown --methods boltz`) and legacy Boltz-only refold subworkflows (`BOLTZ_REFOLD_CORE`, `BOLTZ_REFOLD_SCORING*`, `BOLTZ_COMPARE_*`).
- `bin/find_available_gpu.py` and `--gpu_allocation_detect_process_regex` / `--germinal_gpu_allocation_detect_process_regex` (use `--gpu_devices`).

### Fixed
- OpenFold3 omission reports distinguish unsupported bonds from retained DNA and RNA chains. Chai-1 reports omitted chains and bonds using folding spec chain IDs.
- Single-protein-chain mmCIF assemblies with non-protein entities now receive the folding spec on monomer paths (AF3, Protenix, OpenFold3, Chai-1, Boltz, ESMFold2, RF3) instead of silently dropping entities.
- Multi-chain ipSAE, pDockQ, LIS, `iptm_binder`, and `ipsae2` filter strictly to target-binder pairs (excluding target-target and binder-internal pairs) across all engines including Boltz.
- `bin/bindcraft/bindcraft_scoring.py`: exclude target-internal covalent glycan/disulfide/metal-coordination contacts from clash counts while keeping all binder-target clashes; format multi-chain PyRosetta interfaces as `<binder>_<targets>`; detect 0-1 vs 0-100 B-factor scaling for `i_plddt`; handle modified amino acids in interface residue lists; leave `interface_delta_unsat_hbonds` blank above three chains where Rosetta aborts.
- `bin/refold/normalize_spec_cif.py`: normalize missing or inconsistent `_entity`/`_entity_poly` tables in RF3/RFD4 mmCIFs while leaving valid crystallographic mmCIFs (including homodimers with missing loops and `.cif.gz` files) intact.
- `bin/pdb_to_fasta.py`: read modified amino acids (`MSE`, `SEP`, `TPO`, `PTR`) via Biopython, preserve `UNK` as `X`, exclude free standard-AA HETATM ligands, support `.mmcif`/`.mmcif.gz`, and share one implementation across callers.
- `bin/rmsd4all.py`: preserve explicit `--superimpose-chains` / `--score-chains` ordering rather than file order.
- `FOLD_MSA`: honour `single_sequence = true` on multimer binder-only folds (`SINGLE_SEQ_A3M_PERCHAIN`); `assemble_af2_multimer_msas.py` supports multi-chain binders via `--n-targets` and strips ColabFold `#` headers.
- `rfd4_proteina`: stack per-batch design tables on the union of columns (`bin/concat_tables.py`) so mismatched columns no longer drop `rfd4_*` scores; `COMBINE_RFD3_SCORES` / `COMBINE_RFD4_SCORES` handle empty refold columns cleanly under pandas 3.
- Docker/container fixes: `--shm-size=16g` for Docker (prevents OpenFold3 `/dev/shm` exhaustion), `--boltz_num_workers` override (`0` on arm64 to prevent dataloader deadlocks), writable cache/runtime dirs for RF3 and Quarto under Apptainer/Docker, and `ESMFOLD2_PROCESS` memory set to `58 GB` for 64 GB workstations.
- Nextflow 26 / platform fixes: integer `as int` casts on CLI counts, closure-evaluated `--slurm_account` and refold walltime sizing, disabled report/trace observers on `--help`, fixed unescaped shell variables in `SILENT_FROM_PDBS` and `FOLDSEEK_REMOTE_SEARCH`, fixed `publishDir` placement in `PREPARE_RF3_TEMPLATE` / `RENAME_RF3_TEMPLATE_CHAINS`, fixed single-device `--gpu_devices=0` and dual-GPU `maxForks` configs, fixed matplotlib 3.11 `tick_labels` in BindCraft reporting, and serialised `gh-pages` docs deployment retries.

## [0.3.1] - 2026-09-09

### Added
- BindCraft: support for multiple input PDBs via directory or glob, with per-PDB trajectories and per-target reporting.
- BindCraft report: Wilson 95% confidence intervals on accept rates (overall, per-target, and per binder-length range); length-stratified i_pTM boxplots and accept-rate plots.
- Automatic datestamped Nextflow report/trace/timeline/dag under `${outdir}/logs/` (no DATESTAMP / `-with-report` / `-with-trace` needed in wrappers).

### Changed
- BindCraft batch directories and design names use `<pdbName>_<batchIndex>` (e.g. `batches/PDL1_0/`) instead of a bare integer batch index. BindCraft output CSVs include a `Target` column with the input structure filename.
- BindCraft helper scripts moved to `bin/bindcraft/` (`create_bindcraft_settings.py`, `bindcraft_scoring.py`, `add_bindcraft_target_column.py`).
- M3 platform configs (`m3`, `m3_bdi`): shared SLURM option variables at the top of each file (account, exclude, GPU/CPU presets); all jobs now pass `--exclude=m3t100`.
- BindCraft report headline accept rate collapses MPNN duplicates (unique trajectories with ≥1 accepted design ÷ total trajectories); rate including all accepted MPNN sequences is shown alongside.

### Fixed
- BindCraft report accept summary: trajectory outcomes (Relaxed / LowConfidence / Clashing) now sum to total trajectories; Accepted / Rejected MPNN designs are shown separately.
- BindCraft: process now fails (non-zero exit) when `bindcraft.py` crashes; previously `| tee bindcraft.log` masked the Python exit code so Nextflow marked the task COMPLETED.
- `bin/ipsae.py`: score RF3, native AF2 and Protenix predictions correctly. RF3 is now its own input format (scalar `iptm`, 0-indexed per-atom pLDDT) rather than an AF3 variant; list-wrapped AF2 `pae_model_*.json` and Protenix full-data JSON are accepted; and the structure format is detected from the real file extension, fixing `KeyError: 'id'` on rfd3/Boltz outputs whose `.pdb` filename embeds `.cif`.
- rfd3 modules pull `rc-foundry:0.2.0-weights` as an ordinary container image instead of `oras://`. The image was rebuilt as a multi-layer OCI image, so an `oras://` pull now fails with `ORAS SIF image should have a single layer, found 20`.

## [0.3.0] - 2026-07-09

### Added
- New `--method rfd3` workflow for RFDiffusion3-based binder design using `RosettaCommons/foundry` (RF3 batching, Boltz full-refold scoring, optional FoldSeek on refolded designs).
- Germinal antibody/nanobody design workflow (`--method germinal`).
- FoldSeek structural search (`--do_foldseek`) for the `rfd`, `bindcraft`, `boltzgen`, and `rfd3` workflows. Searches designed binder chains against structural databases (default: CATH50) to identify known folds and annotate results with CATH hierarchy descriptions. Supports local or remote search, gzip output, and optional HTML reports.
- Spartan HPC platform configs `spartan-a100.config` (gpu-a100-short) and `spartan-l40s.config` (gpu-l40s) for University of Melbourne Spartan.
- `conf/platforms/monash_containers.config`: container URL overrides so the `m3`, `m3_bdi` M3/MASSIVE platform configs pull mirrored containers from a Monash local server instead of `ghcr.io`. Some containers (`SILENT_FROM_PDBS`, `MMSEQS_COLABFOLDSEARCH`, FoldSeek) are not yet mirrored and still pull from their original registries.
- RFD workflow docs: table of built-in and bind-mounted HyperMPNN `--pmpnn_weights` checkpoints in the `proteinmpnn_dl_binder_design` container.
- Agent skill at `.agents/skills/nf-binder-design/` for AI-assisted pipeline setup and execution.
- `bin/complex_sasa.py`: per-residue delta SASA for target chains when a binder is removed from a complex, with optional site sums, batch PDB input, and `--min-change-percent` column pruning.
- nf-test `tests/pipeline/compilation.nf.test`: launches `rfd`, `rfd_partial`, and `rfd3` in `-preview` mode to verify every workflow/module compiles; run per Nextflow version with `NXF_VER=<version> nf-test ...` to guard against version-specific DSL parser regressions.

### Changed
- Docs: note Nextflow version compatibility. On Nextflow `26.04+` (new strict parser default), set `NXF_SYNTAX_PARSER=v1` to use the legacy parser.
- Trimmed README.md, testing section moved to `docs/docs/extra/development.md`, general docs cleanup and corrections.
- `manifest.nextflowVersion` now bounds the supported range to `!>=23.04.0, <26.10` (hard failure outside this range).
- Set `nextflow.enable.configProcessNamesValidation = false` to silence the "There's no process matching config selector" warnings printed on every run (only the selected `--method` workflow is included, so the `withName:` selectors for other methods' processes match nothing).

### Fixed
- `germinal`: `--method germinal` no longer crashes with a `MissingPropertyException` when `--germinal_pdb_dir` is omitted; the documented default (`../pdbs` relative to the config) is now inferred correctly (`config_path` is a `Path`, which has no `.parentFile`).
- `rfd3`: legacy `--pmpnn_temperature`, `--pmpnn_augment_eps` and `--pmpnn_omit_aas` flags are now honoured instead of being silently overridden by the modern `--mpnn_*` defaults. The modern name still takes precedence when both are set; defaults are unchanged (temperature `0.1`, structure noise `0`, omit `CX`, sequences-per-structure `1`).
- Nextflow 24.04.3 compatibility: the `rfd3` workflow and `boltz_refold_core` subworkflow no longer trigger the "Variable already defined in the process scope" DSL parser error on Nextflow 24.04.3 (a bug fixed in the 24.10 parser rewrite). Channel/path local variables use plain assignments instead of `def` in these workflow bodies.
- `foldseek`: database names containing `/` (e.g. `Alphafold/UniProt50`, `Alphafold/Swiss-Prot`) now download and search correctly; the download step creates the nested output prefix directory and the local search resolves prefixes nested one level deep.
- `examples/*/nextflow.dual-gpu.config`: fixed `if (params.gpu_devices) { maxForks = ... }` inside `withName:` blocks, which printed a `WARN: Unknown directive 'params'` on every dual-GPU example run and hard-errored (`Unknown config attribute`) if `--gpu_devices` was not passed. Replaced with a plain ternary assignment and a local `params { gpu_devices = '' }` redeclaration so the overlay file can resolve the param without depending on cross-file config evaluation order.
- `rfd`: configurable `RFDIFFUSION` via `rfd_command` and `rfd_model_directory_path` (Pawsey config overrides in `pawsey_setonix.config`; GPU behaviour uses existing `require_gpu` and `gpu_devices`).
- `rfd3`: `RFDIFFUSION3` and `ROSETTAFOLD3` now fail fast with a clear message when `nvidia-smi` is not installed (previously died with a cryptic `command not found` under `set -e`).
- `combine_scores.sh`: updated to the current `results/rfd/af2_initial_guess/{pdbs,scores}` output layout (was still pointing at the pre-reorg `results/af2_initial_guess/...`).

## [0.2.0] - 2026-05-06

### Added
- New `nci_gadi.config` configuration profile for NCI Gadi HPC cluster.
- Initial [nf-test](https://www.nf-test.com/) test scaffold (`nf-test.config`, `tests/`) with a process test for `UNIQUE_ID` and `RFDIFFUSION`; documented in `docs/docs/testing.md`.
- BoltzGen: support for list-valued `entities[].file.path` and multiple entities so all referenced files are staged as Nextflow `path()` inputs. Referenced config YAMLs (`.yaml`/`.yml` in `entities[].file.path`, eg for nanobody scaffolds) and the PDB/CIF files they reference internally are collected and staged so BoltzGen’s per-generation random selection over those configs is preserved.
- Versioned documentation using [mike](https://github.com/jimporter/mike); docs are now deployed for `main` (alias: `latest`), `develop` (alias: `dev`), and version tags.

### Fixed
- Boltz refold RMSD and ipSAE: `BOLTZ_COMPARE_COMPLEX` and `BOLTZ_COMPARE_BINDER_MONOMER` now use Boltz complex chain **A** = binder and **B** = target (from `create_boltz_yaml.py` IDs), while the input design keeps `${binder_chain}` / `${target_chain}`. Previously the same chain letters were used on both structures, which mis-superposed RFD3-style complexes (target A, binder B) and inflated `rmsd_target_aligned_binder` / ruined aligned PDBs; `ipsae.py` now receives `--binder-chain A --target-chain B` for Boltz outputs.
- Boltz: `BOLTZ`, `BOLTZ_COMPARE_COMPLEX`, and `BOLTZ_COMPARE_BINDER_MONOMER` tee `boltz predict` to `.boltz_predict_console.log` and exit 1 if the log contains `ran out of memory, skipping batch` (Boltz may otherwise exit 0 and leave outputs missing).

### Changed
- `merge_scores.py`: drop from the right any column that exists in the current left before each merge so the result has no `_x`/`_y` suffixes; treat `.cif` as path-like (use basename for merge key) in addition to `.pdb`.
- `trim_to_contigs.py`: `parse_contigs()` now supports RFD3 v3 contig format (comma-separated, `/0` as separate element, e.g. `A18-132,/0,65-120`) in addition to v1 style.
- Major project restructure shifting individual workflows into `workflows/`, each launched via a single `main.nf` entry point with the `--method` flag.
  - `--method rfd` for RFdiffusion binder design (previously `main.nf`)
  - `--method rfd_partial` for partial diffusion (previously `partial.nf`)
  - `--method bindcraft` for BindCraft (previously `bindcraft.nf`)
  - `--method boltzgen` for BoltzGen (previously `boltzgen.nf`)
  - `--method boltz_pulldown` for Boltz Pulldown (previously `boltz_pulldown.nf`)
- Modules reorganised into `modules/local/` with workflow-specific subdirectories (`rfd/`, `bindcraft/`, `boltzgen/`, `common/`).
- Extracted common Boltz-2 refolding and scoring logic into `BOLTZ_REFOLD_SCORING` subworkflow (`subworkflows/local/boltz_refold_scoring.nf`).

### Fixed
- BindCraft (`workflows/bindcraft.nf`): omitting `--hotspot_res` no longer fails in `validateHotspotRes` with `Unknown method invocation 'trim' on Boolean type`.
- BindCraft (`workflows/bindcraft.nf`): allow explicit `--hotspot_res=""` to pass through as a no-hotspot BindCraft setting, and normalise empty hotspot list entries before writing settings.
- Declare `bindcraft_batch_size` default in `nextflow.config` so Nextflow does not warn when parsing `modules/local/bindcraft/bindcraft.nf` (unrelated to `-profile m3`).
- `rmsd4all.py`: cap worker processes to the number of pairs so single-pair comparisons (e.g. RFD3_RMSD with one design vs one refold) no longer spawn a large Pool and appear to hang; sequential path is used for one pair with progress logged.
- `rmsd4all.py`: add `--max-structural-iterations` (default 100). Biotite's refinement loop uses `max_iterations=inf` by default and only stops when anchors stabilize; with 3di the anchor set can fail to converge (oscillate) so the loop never exits. Capping iterations fixes the hang; 0 = no limit.
- `rmsd4all.py`: fix use of `array_length` (method) as if it were an attribute; use `len()` for atom counts.

### Removed
- `rmsd4all.py`: remove `--max-ca-for-tm-score` and `--pair-timeout` options.

## [0.1.5] - 2026-01-28

### Added
- New BoltzGen pipeline.
- Refold binder designs with Boltz, with post-AF2ig filtering and 
  RMSD analysis of predicted complex and binder monomer.
- Added DOI (Zenodo) badge to `README.md`, added `CITATION.cff`.
- Some parameter validation for `bindcraft.nf`.
- Write `params.json` to output directory.

### Changed
- Move 'filtering' result folder to 'rfdiffison/filtered'
- Don't output redundant .tsv files to the results directory.
- Changed default `--pmpnn_relax_cycles` from 0 to 3
- Made default queue size 1, for single local GPU mode.
- Added `m3-bdi.config`, site specific for M3/MASSIVE HPC cluster.
- Use the `nf-binder-design-utils` container instead of `mdanalysis`.
- Update config and docs to use -profile for site-specifc configurations

### Fixed
- Fixed Quarto rendering permissions issues (copy Qmd to work folder).

## [0.1.4] - 2025-08-12

### Added
- BindCraft end-to-end workflow with basic HTML report
- GPU allocation heuristics for local multi-GPU workstations.
- HyperMPNN weights download script (`models/download_hypermpnn_weights.sh`).
- New runnable examples in `examples/`.

### Changed
- RFDiffusion `--hotspot_res` no longer requires brackets in `main.nf`.
- Minor tweaks to site-specific configs for `m3` and `mlerp`.

## [0.1.3] - 2025-07-11

### Added
- A plugin system for filtering designs based on calculated metrics.
- `--rfd_filters` parameter to apply filters to RFDiffusion backbones (e.g., `--rfd_filters "rg<25"`).
- Initial filter plugin for radius of gyration (`rg`).
- Integration of BindCraft-derived scoring of designs, as `extra_scores.tsv`. This adds metrics including:
  - Interface score, shape complementarity, dG, and dSASA.
  - Secondary structure percentages (helix, sheet, loop) for the binder and interface.
  - Unrelaxed and relaxed clash scores.
  - Hotspot and target RMSD.
  - Sequence-based metrics like extinction coefficient.
- `--pmpnn_omit_aas` flag to exclude certain amino acids from designs (default 'CX').
- `--rfd_compress_trajectories` flag to gzip RFDiffusion traj/*.pdb files (default `true`).

### Changed
- Filtering results are now saved to a subdirectory named after the pipeline step (in `filtering/rfdiffusion/`).
- The score merging script (`merge_scores.py`) was improved to be more robust and handle an arbitrary number of score files.
- Use more lightweight container for `get_contigs.nf` and `renumber_residues.nf` modules.

### Fixed
- The `gpu_device` parameter is now correctly passed to the partial diffusion process, allowing proper GPU selection.

## [0.1.2] - 2025-06-19

### Added
- Added the `boltz_pulldown.nf` protocol.
- Allow gpu device to be selected.
- Support relaxation in ProteinMPNN (`pmpnn_relax_cycles` can now be non-zero)

### Changed
- Change `dl_binder_design` output filenaming (include "_mpnn{n}" suffix)
- Change RFDiffusion config handling when unspecified
- Docs: Add APPTAINER_TMPDIR and NXF_APPTAINER_CACHEDIR advice to M3-specific docs

### Fixed
- Fix `get_contigs` for multi-chain targets.
- Fix failure that occurred when using `--rfd_batch_size` > 1.

## [0.1.1] - 2025-04-04

### Changed
- Update to use containers from Github package registry

## [0.1] - 2025-03-24

### Added
- Initial version with RFDiffusion->ProteinMPNN->af2_initial_guess binder
  design and partial diffusion pipelines.