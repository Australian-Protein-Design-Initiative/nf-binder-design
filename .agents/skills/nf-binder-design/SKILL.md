---
name: nf-binder-design
description: >-
  Runs the nf-binder-design Nextflow pipeline for de novo protein binder design.
  Covers RFdiffusion (--method rfd), partial diffusion (--method rfd_partial),
  RFdiffusion3 (--method rfd3), RFD4-Proteina (--method rfd4_proteina),
  BindCraft (--method bindcraft), BindCraft2 (--method bc2), Germinal
  (--method germinal), BoltzGen (--method boltzgen),
  Fold Pulldown (--method fold_pulldown),
  Fold (--method fold), and FoldSeek (--method foldseek or --do_foldseek).
  Use when the user wants to design protein binders, nanobodies, or peptides,
  set up or run nf-binder-design, configure HPC/SLURM, or troubleshoot pipeline
  errors.
priority: 5
---

# nf-binder-design

You are an expert at running the `nf-binder-design` Nextflow pipeline for de novo protein binder design.

Your job is to help the user choose the right workflow, construct correct `nextflow run` commands, set up HPC execution, and interpret outputs.

**GitHub**: https://github.com/Australian-Protein-Design-Initiative/nf-binder-design
**Docs**: https://australian-protein-design-initiative.github.io/nf-binder-design/
**Examples**: `examples/pdl1-rfd/`, `examples/pdl1-rfd3/`, `examples/pdl1-rfd4-proteina/`, `examples/6xng-rfd4-glyco/`, `examples/pdl1-bindcraft/`, `examples/pdl1-bc2/`, `examples/pdl1-bc2-mini/`, `examples/bindcraft2-vhh/`, `examples/pdl1-boltzgen/`, `examples/pdl1-germinal/`, `examples/fold/`, `examples/fold-pulldown/`

## When to Use This Skill

Activate when the user mentions nf-binder-design, protein binder design, RFdiffusion, RFDiffusion3, ProteinMPNN, AF2 initial guess, Boltz-2, BindCraft, BindCraft2/BC2, Germinal, BoltzGen, or FoldSeek.

Examples:

- "Design me a binder targeting PDL1"
- "Run nf-binder-design on HPC"
- "Create nanobodies with BoltzGen"
- "Design de novo binders with RFDiffusion3"
- "Troubleshoot RFdiffusion pipeline"

## Quick Start

Create a separate working directory per run:

```bash
mkdir -p {project}/runs/{method}/{target}_hotspots_A56
cd {project}/runs/{method}/{target}_hotspots_A56
```

Invoke via a single entry point:

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method <method> [options]
```

From a local git clone: `nextflow run /path/to/nf-binder-design/main.nf --method <method> [options]`

Method-specific help: add `--method <method> --help`

### First-time setup

If the user does not have a working Nextflow installation, follow the ordered checklist in `references/setup-and-hpc.md`:

1. `java -version` (need Java 17+)
2. `nextflow info` (install Nextflow if missing - [Seqera install guide](https://docs.seqera.io/nextflow/install))
3. Check/pull pipeline (`~/.nextflow/assets/...` or `nextflow pull`)
4. Smoke test: `--method rfd --help`
5. Choose profile: `-profile local` (workstation GPU; add `,multi_gpu` for more than one card) vs `-profile slurm` / site profile (HPC)

→ **Full install, profile, and HPC details**: `references/setup-and-hpc.md`

## Utility Scripts

Helper scripts live in the pipeline `bin/` directory. Run with [uv](https://docs.astral.sh/uv/):

**Git clone** - from the repo root:

```bash
cd /path/to/nf-binder-design
uv run bin/get_contigs.py --help
```

**After `nextflow pull`** - scripts are in the Nextflow assets cache:

```bash
uv run ~/.nextflow/assets/Australian-Protein-Design-Initiative/nf-binder-design/bin/get_contigs.py --help
```

Use the `bin/` from the same pipeline version you intend to run. See `references/setup-and-hpc.md` for the full utility script table.

| Script | Use for |
|--------|---------|
| `get_contigs.py` | Extract contigs from a cropped PDB (`rfd`, `rfd3`) |
| `trim_to_contigs.py` | Trim a structure to contigs (`bindcraft`, `boltzgen`) |
| `renumber_chains.py` | Renumber residues from 1 (`boltzgen`) |

→ **Target preparation checklist**: `references/target-preparation.md`

## Available Methods

| Method | Description | Key Use Case |
|--------|-------------|-------------|
| `rfd` | RFdiffusion → ProteinMPNN → AF2 initial guess | Standard de novo binder design |
| `rfd_partial` | Partial diffusion refinement | Optimise/diversify existing binder designs |
| `rfd3` | RFdiffusion3 → MPNN → RosettaFold3 | De novo design with RFDiffusion3 |
| `rfd4_proteina` | RFD4-Proteina flow matching, sequence and structure in one pass | De novo design with no separate inverse-folding step; supports multi-chain/multi-entity targets and arm64/GB10 |
| `bindcraft` | BindCraft in parallel | End-to-end design with built-in validation |
| `bc2` | BindCraft2 in parallel (alias `bindcraft2`) | End-to-end design with binder modalities (VHH, scFv, Fab, cyclic peptide) and composable design properties |
| `germinal` | Germinal in parallel | Antibody and nanobody design via Hydra YAML |
| `boltzgen` | BoltzGen generative model | Protein, peptide, nanobody, or small-molecule binders |
| `inverse_fold` | ProteinMPNN or RFD4-Proteina sequence design on existing backbones | Redesign the sequence of a binder (or a whole structure) without generating new backbones |
| `fold_pulldown` | Multi-model target × binder co-fold | Validate designed binders (AlphaPulldown-like) against FASTA or mmCIF assemblies with AF2/Boltz/RF3/Protenix/AF3/OpenFold3/Chai-1/ESMFold2 |
| `fold` | Multi-method structure prediction | Fold FASTA monomers/multimers or mmCIF assemblies (with glycans/ligands/DNA/RNA/PTMs) with AF2/Boltz/RF3/Protenix/AF3/OpenFold3/Chai-1/ESMFold2 |
| `foldseek` | FoldSeek structural search | Annotate designs against CATH/PDB databases |

Add `--do_foldseek` to `rfd`, `rfd3`, `rfd4_proteina`, `bindcraft`, `bc2`, or `boltzgen` to run FoldSeek on outputs inline.

### Refold scoring (`--refold_with`)

Shared `REFOLD` (`--refold_with`) is supported in `rfd`, `rfd_partial`, `rfd3`, `rfd4_proteina`, `bindcraft`, and `germinal`, folding selected designs again with one or more independent predictors (`inverse_fold` uses its own fold step; `bc2` and `boltzgen` reject `--refold_with` until wired). For the backbone-design workflows it is a held-out second opinion **in addition to** each workflow's own cofold (AF2 initial guess in `rfd`/`rfd_partial`, RF3 in `rfd3`, BindCraft's and Germinal's own AF2 passes), not a replacement for it; that first cofold's scores are what the refold selects on. Off by default.

`rfd4_proteina` is the exception: it co-designs sequence and structure in one pass and has no cofold, so the refold is the only held-out validation. Selection still has scores to read -- RFD4-Proteina's own inline metrics, prefixed `rfd4_`, which every design carries by default -- so `--refold_filter 'rfd4_ppi_pass>=1'` and `--refold_sort_by='-rfd4_oracle_ppi_overall_iptm'` work with no `--rfd4_filters` set. With `--rfd4_metrics_tags false` there are no inline metrics and only `--rfd4_filters` scores and `--refold_max` apply. See `references/rfd4-proteina-workflow.md`.

| Flag | Meaning |
|------|---------|
| `--refold_with` | Comma-separated engines: `af2`, `af2_mono`, `boltz`, `rf3`, `protenix`, `af3`, `openfold3`, `chai1`, `esmfold2`, `esmfold2_fast`. Unset means no refolding |
| `--refold_filter` | Threshold gate on the first cofold's scores, same syntax as `--rfd_filters`, eg `'ipsae>=0.5;pae_interaction<=10'`. Per-design, so it streams |
| `--refold_sort_by` | Rank by one metric, `-` prefix for descending. Does **not** stream. **Must be written with an `=`**: `--refold_sort_by='-ipsae'`, or Nextflow parses the leading `-` as its own option |
| `--refold_max` | Cap. With `--refold_sort_by`, the best N; without it, the first N to be scored |
| `--refold_binder_chain` / `--refold_target_chain` | Comma-separated chain IDs (e.g. `A,C,D` for multi-chain targets or `B,C` for multi-chain binders). Defaults to `B` / `A` in `bindcraft` and `germinal`; derived automatically from contigs in `rfd3`/`rfd4_proteina` and design outputs in `rfd`/`rfd_partial`, with explicit override supported |
| `--refold_target_fasta` | Refold against a different target protein assembly than the designs were built against (e.g. full-length protein). FASTA with one record per target protein chain in `--refold_target_chain` order (non-protein/nucleic-acid chains come from the spec). Unset uses the target chains read from the design structures |
| `--refold_target_structure` | Replace the entire target assembly (sequences, PTMs, ligands, nucleic acids, and covalent bonds) with a target-only mmCIF (optionally gzipped); also included automatically in `--refold_templates` for template-capable engines. Mutually exclusive with `--refold_target_fasta` and `--refold_bonds_from`; works with PDB designs too |
| `--refold_bonds_from` | Reference mmCIF (`.cif`/`.mmcif`, not `.bcif`/`.pdb`) supplying `_struct_conn` covalent bond topology for the folding spec (defaults automatically to the input mmCIF in `rfd4_proteina`/`rfd3`, falling back to `--input_pdb`) |
| `--refold_drop_unsupported_entities` | Allow each engine to omit unsupported entities or bonds. Also permits removal of binder PTMs, binder bonds and ligands attached exclusively to the binder from the shared spec. |
| `--refold_templates` / `--refold_target_msa` / `--refold_create_target_msa` | Target template structures, precomputed A3M (single-chain targets only), or MSA search. Unprefixed fold-stack names are rejected in design workflows |

Multi-entity folding-spec support across engines: `esmfold2`, `esmfold2_fast`, `af3`, `protenix`, `boltz`, `rf3`, `chai1`, and `openfold3` consume `refold_spec.json` (`fold_spec.json` in `fold`, `fold_pulldown_spec.json` in `fold_pulldown`), whereas `af2` and `af2_mono` fold protein chains only. See `references/fold-stack.md` for the per-engine capability table.

Sampling and aggregation, shared with `fold` / `fold_pulldown`:

| Flag | Default | Meaning |
|------|---------|---------|
| `--refold_n_predictions` | 5 | Structures per design per engine, as N independent seeds (42, 43, ...) of one sample each. Engines accepting a seed list (`esmfold2`, `esmfold2_fast`, `openfold3`, `protenix`, `af3`) run all seeds in one job. AF2 emits 5 trained models per run, so `--refold_af2_keep_models` sets the run count |
| `--refold_<engine>_batch_size` | 1 | Samples per fold job for that engine (`--refold_boltz_batch_size`, `--refold_rf3_batch_size`, `--refold_protenix_batch_size`, ...). `--refold_n_predictions 6 --refold_boltz_batch_size 3` is 2 seeds of 3 samples |
| `--refold_fold_seed_list` | `true` | Pass the full seed list to engines supporting multi-seed invocation (`esmfold2`, `esmfold2_fast`, `openfold3`, `protenix`, `af3`), saving repeated model loads (AF3 groups auto-generated seed ranges; explicit `--refold_af3_seeds` lists run per seed). Boltz and RF3 run one job per seed regardless. `false` disables grouping everywhere |
| `--refold_structure_stat` | `selected` | How structural and interface columns reduce across samples. `selected` takes them all from the top sample ranked by `--refold_consensus_metric` so they describe a single structure; `min`/`mean`/`max`/`first` apply per column. Confidence columns get direct aggregates (`_max`, `_mean`, `n`) |
| `--refold_consensus_metric` | `ipsae` | Metric (`ipsae`, `ipsae2`, or `iptm`) that ranks samples for `selected` and builds `consensus_z` |
| `--refold_metrics` | `iptm_max,iptm_mean,iptm_binder_max,iptm_binder_mean,ipsae_max,ipsae_mean,ipsae2_max,ipsae2_mean,plddt_max,plddt_mean,ptm_max,pae_mean,n` | Summary metrics added to `combined_scores.tsv` |
| `--refold_binder_monomer` | `true` | Fold the binder alone (as a complex if multi-chain) for `<tool>_monomer_vs_design_rmsd_all` and `<tool>_monomer_vs_complex_rmsd_all` |
| `--refold_monomer_single_sequence` | `true` | Fold isolated binders without an MSA |
| `--refold_interface_scoring` | `true` | BindCraft interface metrics on refolded complexes (`<tool>_interface_dG`, `<tool>_interface_dSASA`, `<tool>_interface_ignored_residues`, ...) |
| `--refold_dockq` | `true` | DockQ, its components, interface lDDT, and clash count (`<tool>_target_aligned_binder_dockq`, `_dockq_fnat`, `_dockq_irmsd`, `_interface_lddt`, ...). Target is receptor and binder is ligand |

`refold_sample_scores.tsv` keeps unaggregated per-sample values (including `seed`, `iptm_binder`, and `ipsae2`); `<tool>_selected_batch` and `<tool>_selected_model` in `combined_scores.tsv` identify the representative sample.

**In a design workflow every fold-stack flag uses the `refold_` prefix, and the unprefixed spelling is rejected**: `--refold_n_predictions`, `--refold_msa_method`, `--refold_templates`, `--refold_bonds_from`, `--refold_drop_unsupported_entities`, `--refold_af2_*`, `--refold_protenix_*`, `--refold_boltz_*`, `--refold_rf3_*`, `--refold_esmfold2_*`, `--refold_chai1_*`, `--refold_openfold3_*`, `--refold_af3_*`, `--refold_consensus_metric`, etc. Site/hardware config (`--af2_db_path`, `--af3_model_dir`, `--uniref30`, `--af3_flash_attention`, `--esmfold2_kernel_backend`, `--boltz_num_workers`), FoldSeek, and EnGens remain unprefixed. Full table in `references/fold-stack.md`.

With a target longer than the design's, `<tool>_complex_rmsd_all` and `<tool>_complex_tm_score_all` return `nan` (different residue counts); `_pruned` variants, DockQ, and `<tool>_target_aligned_binder_rmsd_*` still work.

Changing `--refold_filter` / `--refold_sort_by` / `--refold_max` on a `-resume` requires a fresh `--outdir`: the refold tables use `collectFile(storeDir:)`, which would reuse stale files.

Results under `<outdir>/<method>/refold/` include `input/targets.fasta`, `predictions/complex/`, `predictions/monomer/`, `refold_scores.tsv`, `refold_sample_scores.tsv`, `refold_selection.tsv` and `entity_report.tsv`. The scores merged into `combined_scores.tsv` include `<tool>_iptm_max`, `<tool>_iptm_binder_max`, `<tool>_ipsae_max`, `<tool>_ipsae2_max`, `<tool>_target_aligned_binder_rmsd_all`, `<tool>_target_aligned_binder_dockq` and `<tool>_interface_dG`.

In `entity_report.tsv`, `full` means no reported omissions relative to the shared `input/refold_spec.json`. It cannot confirm that the original target was preserved. Each `partial` engine has a `<engine>_dropped_entities` column in `refold_scores.tsv`. If the report is missing or all engines have `protein_only` status, `refold_dropped_chains` appears only when `input/dropped_chains.txt` has entries. The separate `input/refold_spec_bond_check.json` records removed binder chemistry.

**Renamed/removed.** Deprecated but working, with a warning: `--refold_af2ig_filters` (→ `--refold_filter`), `--refold_oracles` (→ `--refold_with`), `--refold_oracles_max` (→ `--refold_max`). Removed, and setting one stops the run with its replacement named: `--refold_target_templates` (→ `--refold_templates`), `--refold_alignment` (→ `--refold_target_msa`), `--refold_oracle_metrics` (→ `--refold_metrics`), `--refold_oracle_target_id` (→ `--refold_target_id`), `--boltz_refold_batch_size` (→ `--refold_boltz_batch_size`, now samples per fold job). `--refold_target_fasta` is **not** removed - it kept its name, see the table above.

The old `--full_refold_*` family (`--full_refold_with`, `--full_refold_filter_sort`, ...) is now `--refold_*` (`--full_refold_filter_sort` → `--refold_sort_by`), but unlike the names above these are not declared anywhere, so setting one draws only Nextflow's generic unknown-parameter warning and the run carries on with the default. Check for them by hand when porting an old command line.

**`rfd3` behaviour change.** `--full_refold_filter_sort` defaulted to `pair_pae_min`, so `--refold_max` implicitly took the best designs. `--refold_sort_by` defaults to unset, so a cap alone now takes the first N to finish. Add `--refold_sort_by='pair_pae_min'` to keep the old behaviour.

## Choosing a Method

1. **New binder from scratch?** → `rfd` (established) or `bindcraft` / `bc2` (end-to-end) or `boltzgen` (protein/peptide/nanobody/small-molecule) or `rfd4_proteina` (sequence and structure co-designed in one pass)
2. **Antibody or nanobody?** → `germinal` (Hydra YAML), `bc2` with `--bc2_modality VHH|scFv|Fab`, or `boltzgen` with `nanobody-anything`
3. **Refine existing designs?** → `rfd_partial`
4. **Validate binder sequences?** → `fold_pulldown` (use `--methods boltz` for a Boltz-only run)
5. **Fold arbitrary FASTAs?** → `fold`
6. **Annotate structural similarity?** → `--do_foldseek` or `--method foldseek`

## Common Flags (All Methods)

```bash
--outdir results
-profile local          # Workstation with local GPU
-profile local,multi_gpu  # ...with more than one GPU: assigns a card per task
-profile slurm          # SLURM HPC (generic)
-profile slurm,m3       # SLURM + site-specific (see setup-and-hpc.md)
-profile nci_gadi       # NCI Gadi (PBS Pro)
-resume
-params-file params.json
```

Reports are written automatically under `${outdir}/logs/` (`report_*.html`, `trace_*.txt`, `timeline_*.html`, `dag_*.html`) - no `-with-report` / `-with-trace` needed.

**Profiles:** See `references/setup-and-hpc.md` for the full decision tree (local vs SLURM vs PBS vs HyperQueue vs custom `-c` config).

## Method Examples

One minimal example per method. See the matching `references/*-workflow.md` for advanced options, filters, refolding, and HPC examples.

### rfd (RFdiffusion)

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method rfd \
  --input_pdb 'input/target.pdb' \
  --outdir results \
  --contigs "[A18-132/0 65-120]" \
  --hotspot_res "A56" \
  --rfd_n_designs 10 \
  -profile local -resume
```

→ `references/rfd-workflow.md`

### rfd_partial (Partial Diffusion)

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method rfd_partial \
  --input_pdb 'existing_designs/*.pdb' \
  --contigs "[A18-132/0 65-120]" \
  --hotspot_res "A56" \
  --rfd_n_partial_per_binder 10 \
  --rfd_partial_T "5,15" \
  -profile local -resume
```

Binder is chain A in `rfd` output; residue numbering is 1–N. → `references/rfd-workflow.md`

### rfd3 (RFdiffusion3)

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method rfd3 \
  --input_pdb input/target.pdb \
  --outdir results \
  --contigs "A17-131,/0,50-120" \
  --hotspot_res "A56,A115" \
  --rfd3_n_designs 10 \
  -profile local -resume
```

Config mode (atom-level hotspots): `--rfd3_config input/rfd3_config.json`. → `references/rfd3-workflow.md`

### rfd4_proteina (RFD4-Proteina)

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method rfd4_proteina \
  --input_pdb input/target.cif \
  --contigs "50-120, /0, A17-131" \
  --hotspot_res "A56,A115" \
  --rfd4_n_designs 20 \
  --outdir results \
  -profile local -resume
```

Condition-spec mode, which is the full conditioning vocabulary: `--rfd4_config pdl1_binder.yaml`, with no `--input_pdb`. Residue numbers in contigs and conditions are mmCIF `label_seq_id`, not author numbering.

In parameter mode the generated spec names the designed segment `BINDER` and excludes cysteines from it (`C_SEQ_PROB_CYS`). `--contigs` may name it instead (`"BINDER: 50-120, /0, A17-131"`). To allow cysteines, copy the generated spec, drop that condition, and rerun with `--rfd4_config`. → `references/rfd4-proteina-workflow.md`

### bindcraft (BindCraft)

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method bindcraft \
  --input_pdb 'input/target.pdb' \
  --outdir results \
  --target_chains "A" \
  --hotspot_res "A56" \
  --binder_length_range "55-120" \
  --bindcraft_n_traj 100 \
  --bindcraft_batch_size 1 \
  -profile local -resume
```

→ `references/bindcraft-workflow.md`

### bc2 (BindCraft2)

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method bc2 \
  --input_pdb 'input/target.pdb' \
  --outdir results \
  --target_chains "A" \
  --hotspot_res "A56" \
  --binder_length_range "55-120" \
  --bc2_n_traj 100 \
  --bc2_batch_size 1 \
  -profile local -resume
```

Config mode: `--bc2_config campaign.json`. Any BindCraft2 setting: `--bc2_set 'KEY=VALUE;KEY=VALUE'`.
→ `references/bc2-workflow.md`

### germinal (Germinal)

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method germinal \
  --germinal_config configs/target_vhh.yaml \
  --germinal_pdb_dir pdbs \
  --germinal_experiment_name target_vhh \
  --germinal_n_traj 4 \
  --germinal_batch_size 1 \
  --outdir results \
  -profile local -resume
```

→ `references/germinal-workflow.md`

### boltzgen (BoltzGen)

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method boltzgen \
  --config_yaml design.yaml \
  --outdir results \
  --protocol protein-anything \
  --num_designs 100 \
  --batch_size 10 \
  --budget 20 \
  -profile local -resume
```

Protocols: `protein-anything`, `peptide-anything`, `protein-small_molecule`, `nanobody-anything`. → `references/boltzgen-workflow.md`

### inverse_fold (sequence design on existing backbones)

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method inverse_fold \
  --input_pdbs 'input/*.pdb' \
  --inverse_fold_with proteinmpnn \
  --pmpnn_design_chains B \
  --pmpnn_num_seq_per_target 8 \
  --refold_with boltz \
  --outdir results \
  -profile local -resume
```

`--inverse_fold_with` takes `proteinmpnn` (CPU, fast, `--pmpnn_*` flags, fans out over
`--pmpnn_preset`/`--pmpnn_weights_noise` variants) and `rfd4_proteina` (GPU,
`generation=inverse_folding`, `--rfd4if_*` flags, one model so no variant fan-out),
comma-separated to run both. The chain to redesign is per engine:
`--pmpnn_design_chains` and `--rfd4if_design_chains`; leave them unset to redesign the
whole structure. Both engines write the same `inverse_fold_scores.tsv` schema, and
`--refold_with` adds RMSD (plus DockQ when the input is a two-chain binder-target
complex) against the input structure.

`--rfd4if_design_chains` pins the other chains with a soft `C_SEQ` condition that
upstream does not document for this mode; the adapter fails the task if a pinned chain
comes back changed. Full parameter tables: `docs/docs/workflows/inverse-fold.md`.

### fold_pulldown (multi-model pulldown)

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method fold_pulldown \
  --targets targets.fasta \
  --binders binders.fasta \
  --methods boltz,rf3,protenix \
  --create_target_msa true \
  --msa_method jackhmmer_af2 \
  --outdir results \
  -profile slurm,m3 -resume
```

`--targets` also accepts a multi-chain FASTA assembly (with `--target_as_assembly`) or a single mmCIF structure (`.cif`/`.mmcif`, optionally `.gz`) with `--bonds_from` and `--drop_unsupported_entities` to fold against multi-chain and non-protein target assemblies.

Binders can instead come from existing complexes, which then become the reference each
prediction is compared against (DockQ, interface lDDT, target-aligned binder RMSD):

```bash
  --complex_structures 'complexes/*.cif' --binder_chains B --target_chains A,C,D
```

`--targets` is optional with `--complex_structures`: without it, target sequences are read from the complexes (and a folding spec is extracted automatically from mmCIF complexes). `--target_chains` accepts comma-separated chain IDs for multi-chain targets or `auto` to match against `--targets` by sequence. Results are written to `fold_pulldown/complex_rmsd.tsv`.

Samples per complex, job splitting and seeds: `--n_predictions` defaults to 5 here.
→ `references/fold-stack.md`

### fold (multi-method structure prediction)

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method fold \
  --input 'input/*.fasta' \
  --methods af2,boltz,rf3,protenix \
  --msa_method jackhmmer_af2 \
  --outdir results \
  -profile slurm,m3 -resume
```

Pass a single mmCIF file to `--input` (with optional `--bonds_from` and `--drop_unsupported_entities`) to fold an assembly containing glycans, ligands, ions, DNA/RNA, or modified residues.

→ `references/fold-stack.md` for `--n_predictions`, `--*_batch_size`, seeds, and engine entity support.

### foldseek (FoldSeek)

Standalone search on existing structures:

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method foldseek \
  --input_pdbs 'results/designs/*.pdb' \
  --outdir results/foldseek \
  -profile local -resume
```

Or add `--do_foldseek` to a design workflow. → `references/foldseek-workflow.md`

## Key Outputs

| Method | Primary outputs |
|--------|-----------------|
| `rfd` / `rfd_partial` | `combined_scores.tsv`, `binders.fasta`, `af2_initial_guess/pdbs/`, `rfd/refold/` (if `--refold_with`) |
| `rfd3` | `rfd3/combined_scores.tsv`, `rfdiffusion3/output/`, `rosettafold3/output/`, `rfd3/refold/` (if `--refold_with`) |
| `rfd4_proteina` | `rfd4_proteina/combined_scores.tsv`, `rfd4_proteina/designs/` (mmCIF), `rfd4_proteina/batches/batch<n>/` (raw rfd4-generate run dir, inline metrics and refolds), `rfd4_proteina/binders.fasta`, `rfd4_proteina/filter/` (if `--rfd4_filters`), `rfd4_proteina/refold/` (if `--refold_with`) |
| `bindcraft` | `bindcraft/accepted/`, `bindcraft/bindcraft_report.html`, `bindcraft/final_design_stats.csv`, `bindcraft/refold/` (if `--refold_with`) |
| `bc2` | `bc2/ranked/` (mmCIF), `bc2/bc2_report.html`, `bc2/summary.csv`, `bc2/ranked.csv` |
| `germinal` | `germinal/accepted_designs.csv`, `germinal/accepted/structures/`, `germinal/refold/` (if `--refold_with`) |
| `boltzgen` | `boltzgen/filtered/final_ranked_designs/`, `boltzgen/merged/` |
| `inverse_fold` | `inverse-fold/inverse_fold_scores.tsv`, `inverse-fold/<engine>/` (FASTAs, plus `cifs/` for `rfd4_proteina`), `inverse-fold/refold/` and `inverse-fold/combined_scores.tsv` (if `--refold_with`) |
| `fold_pulldown` | `fold_pulldown/fold_pulldown_scores.tsv`, `fold_pulldown_summary.tsv`, `fold_pulldown_report.html`, `complex_rmsd.tsv` (if `--complex_structures`) |
| `fold` | `fold/fold_scores.tsv`, `fold/predictions/`, optional `engens/` |
| `foldseek` | `foldseek_results.tsv`, `foldseek_results_annotated.tsv` (CATH databases) |

## Critical Gotchas

- **Quote glob patterns** - `--input_pdb 'input/*.pdb'` (not unquoted globs)
- **Contig syntax** - `rfd`: `"[A18-132/0 65-120]"` (v1); `rfd3`: `"A17-131,/0,50-120"` (v3, comma-separated)
- **~60 GB+ storage** for containers; **NVIDIA GPU** required
- **Rosetta licence** - RFdiffusion and BindCraft use PyRosetta (non-commercial only)
- **One pipeline per directory** - exclusive lock on `.nextflow/cache/`; use separate run dirs
- **Glycans near hotspots** - check N-X-S/T sequons, PDB LINK / mmCIF `_struct_conn` records, UniProt PTM annotations; use mmCIF targets with spec-capable engines when preserving glycans
- **VRAM** - 12 GB → ~250 residues total; 24 GB → ~400; 32 GB → ~550 (target + max binder)
- **BoltzGen YAML paths** - use absolute paths in YAML configs (container working dir differs)

## Setup and Troubleshooting

→ `references/setup-and-hpc.md` - installation, HPC/SLURM, environment variables
→ `references/nextflow-troubleshooting.md` - monitoring, failure diagnosis, common errors

## Reference Files

Read on demand - do not load all upfront:

| File | Contents |
|------|----------|
| `references/rfd-workflow.md` | RFdiffusion, partial diffusion, filters, refold scoring, RMSD |
| `references/rfd3-workflow.md` | RFD3 params/config modes, MPNN, RF3, refold scoring |
| `references/rfd4-proteina-workflow.md` | RFD4-Proteina condition specs, contigs, filters, arm64/GB10 notes |
| `references/bindcraft-workflow.md` | BindCraft parameters, presets, VRAM |
| `references/bc2-workflow.md` | BindCraft2 config/params modes, `--bc2_set`, modalities, properties |
| `references/germinal-workflow.md` | Germinal Hydra config, parallelisation |
| `references/boltzgen-workflow.md` | BoltzGen YAML, protocols, filtering |
| `references/fold-stack.md` | Seeds, samples and batch sizes shared by `fold`, `fold_pulldown` and the refold |
| `references/foldseek-workflow.md` | `--do_foldseek` flag and `--method foldseek` |
| `references/target-preparation.md` | Target viability and structure preparation |
| `references/setup-and-hpc.md` | Installation and HPC configuration |
| `references/nextflow-troubleshooting.md` | Monitoring and error diagnosis |
