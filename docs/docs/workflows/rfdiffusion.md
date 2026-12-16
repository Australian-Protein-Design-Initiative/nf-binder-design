# RFdiffusion Workflows

![RFdiffusion workflow](../images/rfd-workflow.png)

RFdiffusion-based workflows for _de novo_ protein binder design.

## Overview

The RFdiffusion workflows include:

- **`--method rfd`**: Complete binder design pipeline (RFdiffusion → ProteinMPNN → AlphaFold2 initial guess)
- **`--method rfd_partial`**: Partial diffusion refinement of existing designs or complexes (RFdiffusion Partial Diffusion → AlphaFold2 initial guess)

Both can optionally run [refold scoring](../subworkflows/refold.md) (`--refold_with`) after AF2 initial guess, folding selected designs again with one or more independent predictors.

## General Information

### Command-line Options

For any workflow, you can see available options with `--method rfd --help` or `--method rfd_partial --help`:

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method rfd --help

nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method rfd_partial --help
```

### Parameters File

Parameter command-line options (those prefixed with `--`) can also be defined in a `params.json` file:

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method rfd \
  -params-file params.json
```

eg:
```json
{
    "hotspot_res": "A473,A995,A411,A421",
    "rfd_n_designs": 10
}
```

Parameter names typically mirror the equivalent command-line options in the underlying tools, often prefixed with `rfd_` or `pmpnn_` etc.

## Key Outputs

Outputs are stored in the `results` directory by default (or the path specified by `--outdir`).

- `combined_scores.tsv`: Combined scores for all designs

This file includes the key AF2 initial guess scores `pae_interaction` and `plddt_binder`, etc, as well as several shape scores (`rg`, `dmax`, etc), the binder sequence, and some extra BindCraft-style scores.

The `rfdiffusion` `proteinmpnn` and `af2_initial_guess` directories contain the intermediate files for these steps. The 'initial guess' complex structures are in `af2_initial_guess/pdbs`.

- `results/binders.fasta`: FASTA sequences of the binders

----

### Refold scoring (optional)

`--refold_with` folds selected designs again, after AF2 initial guess, with one or more independent predictors. See [Refold Scoring](../subworkflows/refold.md) for the full parameter set; this section covers what it adds to the `rfd` and `rfd_partial` outputs.

```bash
--refold_with boltz \
--refold_filter "pae_interaction<=10;plddt_binder>=80" \
--refold_max 100 \
--refold_use_msa_server
```

`--refold_filter` is a threshold gate on the AF2 initial guess scores, so designs stream through to the refold as they are scored. `--refold_max` caps how many are refolded: add `--refold_sort_by` (written with an `=`, for example `--refold_sort_by='-ipsae'`) to take the best N rather than the first N to finish.

Refold outputs land under `results/rfd/refold/` (or `results/rfd_partial/refold/`):

| Path | Contents |
|------|----------|
| `refold_scores.tsv` | One row per design, merged into `combined_scores.tsv` |
| `refold_sample_scores.tsv` | One row per refolded sample, nothing reduced |
| `refold_selection.tsv` | Every design with its selection verdict, rank and sort value |
| `predictions/complex/` | The refolded complexes |
| `predictions/monomer/` | The binder folded on its own |
| `rmsd/aligned/` | Superimposed structures from the RMSD comparisons, with `--refold_output_rmsd_aligned` |

`combined_scores.tsv` gains one set of engine-prefixed columns per engine named in `--refold_with`, alongside the AF2 initial guess scores it always carries. The ones most useful for judging a binder:

- **`<tool>_target_aligned_binder_rmsd_all`**: superimpose on the target, measure the binder. Low values (<~3.5 Å) indicate the binder came back in the pose it was designed for. High values indicate the refold puts it in a different site or pose than AF2 initial guess did.
- **`<tool>_monomer_vs_complex_rmsd_all`**: the binder folded alone against the binder in the refolded complex. Low values mean the binder structure is similar whether predicted alone or in complex, which is a good sign for a stable, foldable binder.
- **`<tool>_iptm_max`, `<tool>_ipsae_max`**: the refold's confidence in the interface.
- **`<tool>_interface_dG`, `<tool>_interface_dSASA`, ...**: BindCraft interface metrics on the refolded complex. The equivalent metrics on the AF2 initial guess models are still calculated and still in the table.
- **`consensus_z`**: a cross-engine z-score, when more than one engine is named.

## Binder Design with RFdiffusion (--method rfd)

### Single Node or Local Workstation

Simple example for local execution:

```bash
OUTDIR=results
mkdir -p $OUTDIR/logs

nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
    --method rfd \
    --input_pdb target.pdb \
    --outdir $OUTDIR \
    --contigs "[A371-508/A753-883/A946-1118/A1135-1153/0 70-100]" \
    --hotspot_res "A473,A995,A411,A421" \
    --rfd_n_designs=10 \
    --rfd_batch_size 1 \
    -resume \
    -profile local
```

### Parallel tasks on an HPC Cluster

Here's a more complex 'kitchen sink' example using `-profile slurm,m3` for the M3 HPC cluster:

```bash
#!/bin/bash

# Ensure tmp directory has enough space
export TMPDIR=$(realpath ./tmp)
export NXF_TEMP=$TMPDIR
mkdir -p $TMPDIR

# Set apptainer cache directory (change to your scratch path)
export NXF_APPTAINER_CACHEDIR=/path/to/scratch2/apptainer_cache
export NXF_APPTAINER_TMPDIR=$TMPDIR

# Load Nextflow module (if available on your HPC)
module load nextflow/24.04.3 || true

nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
    --method rfd \
    --slurm_account=ab12 \
    --input_pdb 'input/target_cropped.pdb' \
    --design_name my-binder \
    --outdir results \
    --contigs "[B346-521/B601-696/B786-856/0 70-130]" \
    --hotspot_res "B472,B476,B484,B488" \
    --rfd_n_designs=1000 \
    --rfd_batch_size=5 \
    --rfd_filters="rg<20" \
    --rfd_model_path="/models/rfdiffusion/Complex_beta_ckpt.pt" \
    --rfd_extra_args='potentials.guiding_potentials=["type:binder_ROG,weight:7,min_dist:10"] potentials.guide_decay="quadratic"' \
    --pmpnn_seqs_per_struct=2 \
    --pmpnn_relax_cycles=5 \
    --pmpnn_weights="/models/HyperMPNN/retrained_models/v48_020_epoch300_hyper.pt" \
    --af2ig_recycle=3 \
    --refold_with=boltz \
    --refold_filter="pae_interaction<=10;plddt_binder>=80" \
    --refold_max=100 \
    --refold_sort_by='pae_interaction' \
    --refold_use_msa_server=true \
    --refold_templates='input/full/' \
    -profile slurm,m3 \
    -resume
```

### Key Parameters

| Flag | Description |
|------|-------------|
| `--input_pdb` | Target protein structure |
| `--contigs` | Contig definition for RFdiffusion |
| `--hotspot_res` | Hotspot residues (comma-separated) |
| `--rfd_n_designs` | Number of designs to generate |
| `--rfd_filters` | Filter expression (e.g., `"rg<20"`) |
| `--rfd_model_path` | Path to a custom RFdiffusion model |
| `--rfd_extra_args` | Extra arguments passed to RFdiffusion (e.g. guiding potentials) |
| `--pmpnn_seqs_per_struct` | Number of sequences per backbone design with ProteinMPNN |
| `--pmpnn_relax_cycles` | Number of FastRelax cycles for ProteinMPNN |
| `--pmpnn_weights` | Path to ProteinMPNN checkpoint ([available weights](#proteinmpnn-weights); default vanilla `v_48_020`) |
| `--pmpnn_temperature` | Sampling temperature for ProteinMPNN (default `0.000001`) |
| `--pmpnn_augment_eps` | Gaussian noise (Å) added to input coordinates at inference (default `0`) |
| `--pmpnn_omit_aas` | One-letter residue types to exclude from design (default `CX`) |
| `--af2ig_recycle` | Number of recycles for AF2 initial guess |

#### Refold Scoring (`--refold_with`)

`--refold_with` turns refolding on; the designs that go through it are chosen from the AF2 initial guess scores. Both the complex and the unbound binder monomer are folded.

| Flag | Description |
|------|-------------|
| `--refold_with` | Comma-separated engines, eg `boltz` or `boltz,chai1`. Unset (default) means no refolding |
| `--refold_filter` | Threshold gate on the AF2IG scores (e.g., `"pae_interaction<=10;plddt_binder>=80"`) |
| `--refold_sort_by` | Rank by one metric before `--refold_max` takes the best; write it with an `=` |
| `--refold_max` | Maximum number of designs to refold (e.g., `100`) |
| `--refold_use_msa_server` | Use the public ColabFold MMseqs2 server for MSA generation |
| `--refold_templates` | Known structures matched to the folded chains by sequence alignment |

See [Refold Scoring](../subworkflows/refold.md) for the rest, including the engine-prefixed output columns.

> `--refold_af2ig_filters` is the old name for `--refold_filter`. It still works and warns. Refolding takes its MSA and template choices from the fold stack, under their `--refold_` names: `--refold_create_target_msa`, `--refold_target_msa`, `--refold_use_msa_server`, `--refold_templates`. The unprefixed spellings are not read in a design workflow, and fail the run naming the one to use. `--refold_alignment` and `--refold_target_templates` are still an error, naming `--refold_target_msa` and `--refold_templates` as their replacements. `--refold_target_fasta` kept its name: it refolds the selected designs against a target other than the one they were built against.

We use `-profile slurm,m3` to use pre-defined configuration files specific to the M3 HPC cluster.  You could also use the `-c` flag to point to a custom configuration file.

`--slurm_account=<your_account_id>` is required if you have multiple SLURM accounts and need to use a specific one.

Other site-specific `-profile` options are provided in `conf/platforms/`:

- `m3` - Monash M3 cluster
- `m3_bdi` - Monash M3 cluster with access to the `bdi` partitions
- `mlerp` - the MLeRP HPC cluster
- `nci_gadi` - NCI Gadi HPC (PBS Pro)

These can be adapted to other HPC clusters - pull requests are welcome !

## FoldSeek Structural Search (Optional)

After AF2 initial guess scoring, you can optionally run [FoldSeek](https://github.com/steineggerlab/foldseek) structural similarity search on the designs. The binder chain is automatically extracted from each AF2IG complex: only the binder is searched, not the full target–binder complex.

FoldSeek summary results are output to `{outdir}/foldseek/{database_name}/`. See [FoldSeek output format](../subworkflows/foldseek.md#output-format) for details.

### Enabling FoldSeek

Add `--do_foldseek` to your RFD command:

```bash
nextflow run main.nf --method rfd \
  --input_pdb target.pdb --contigs "[A1-100/0 70-100]" \
  --do_foldseek
```

### Design Selection for FoldSeek

FoldSeek operates on a subset of AF2IG designs, controlled by `--foldseek_af2ig_filters`:

- **If `--foldseek_af2ig_filters` is set**: only designs passing these filters are searched
- **If `--foldseek_af2ig_filters` is unset (default)**: falls back to `--refold_filter` if set
- **If neither is set**: all AF2IG designs are searched

This means if you are already using `--refold_filter` to select designs for refolding, FoldSeek will automatically search the same subset of designs. You can override this with explicit `--foldseek_af2ig_filters` to search a different (e.g., broader) subset.

```bash
# FoldSeek uses the same filters as the refold (automatic fallback)
nextflow run main.nf --method rfd \
  --input_pdb target.pdb --contigs "[A1-100/0 70-100]" \
  --refold_filter "pae_interaction<=10;plddt_binder>=80" \
  --do_foldseek

# Or specify separate, broader filters to send more designs to FoldSeek
nextflow run main.nf --method rfd \
  --input_pdb target.pdb --contigs "[A1-100/0 70-100]" \
  --refold_filter "pae_interaction<=10;plddt_binder>=80" \
  --foldseek_af2ig_filters "pae_interaction<=15" \
  --do_foldseek
```

All common `--foldseek_*` flags (database, search mode, output options, CATH annotation) are documented in the [FoldSeek subworkflow docs](../subworkflows/foldseek.md#command-line-options).

## Partial Diffusion on Binder Designs (--method rfd_partial)

Refine existing binder designs with partial diffusion:

```bash
OUTDIR=results
mkdir -p $OUTDIR/logs

# Generate 10 partial designs for each binder, in batches of 5
# Note the 'single quotes' around the '*.pdb' glob pattern!
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
    --method rfd_partial \
    --input_pdb 'my_designs/*.pdb' \
    --rfd_n_partial_per_binder=10 \
    --rfd_batch_size=5 \
    --hotspot_res "A473,A995,A411,A421" \
    --rfd_partial_T=2,5,10,20 \
    -profile local
```

The `--refold_*` parameters, as used above for the `--method rfd` workflow, can also be used here if you'd like to refold the best designs with an independent predictor.

> ⚠️ Note - if you are applying partial diffusion to designs output from the `--method rfd` workflow, the binder will be chain A, with other chains named B, C, etc., regardless of the original target PDB chain IDs. Residue numbering is sequential 1 to N. Your hotspots should be adjusted to account for this !

## ProteinMPNN weights

The `rfd` workflow runs [dl_binder_design](https://github.com/nrbennet/dl_binder_design) ProteinMPNN inside a `proteinmpnn_dl_binder_design` Apptainer image. Pass a checkpoint with **`--pmpnn_weights`** with one of the following paths; when unset, dl_binder_design uses vanilla ProteinMPNN **`v_48_020`** (0.2 Å training noise).

**Built-in checkpoints** (under `/app/dl_binder_design/mpnn_fr/ProteinMPNN/` in the default container):

| Model family | Training noise (Å) | Checkpoint filename | `--pmpnn_weights` path |
|--------------|-------------------|---------------------|------------------------|
| Vanilla (ProteinMPNN) | 0.02 | `v_48_002.pt` | `/app/dl_binder_design/mpnn_fr/ProteinMPNN/vanilla_model_weights/v_48_002.pt` |
| Vanilla (ProteinMPNN) | 0.10 | `v_48_010.pt` | `/app/dl_binder_design/mpnn_fr/ProteinMPNN/vanilla_model_weights/v_48_010.pt` |
| Vanilla (ProteinMPNN) | 0.20 | `v_48_020.pt` | `/app/dl_binder_design/mpnn_fr/ProteinMPNN/vanilla_model_weights/v_48_020.pt` |
| Vanilla (ProteinMPNN) | 0.30 | `v_48_030.pt` | `/app/dl_binder_design/mpnn_fr/ProteinMPNN/vanilla_model_weights/v_48_030.pt` |
| Soluble (SolubleMPNN) | 0.02 | `v_48_002.pt` | `/app/dl_binder_design/mpnn_fr/ProteinMPNN/soluble_model_weights/v_48_002.pt` |
| Soluble (SolubleMPNN) | 0.10 | `v_48_010.pt` | `/app/dl_binder_design/mpnn_fr/ProteinMPNN/soluble_model_weights/v_48_010.pt` |
| Soluble (SolubleMPNN) | 0.20 | `v_48_020.pt` | `/app/dl_binder_design/mpnn_fr/ProteinMPNN/soluble_model_weights/v_48_020.pt` |
| Soluble (SolubleMPNN) | 0.30 | `v_48_030.pt` | `/app/dl_binder_design/mpnn_fr/ProteinMPNN/soluble_model_weights/v_48_030.pt` |
| CA-only (ProteinMPNN) | 0.02 | `v_48_002.pt` | `/app/dl_binder_design/mpnn_fr/ProteinMPNN/ca_model_weights/v_48_002.pt` |
| CA-only (ProteinMPNN) | 0.10 | `v_48_010.pt` | `/app/dl_binder_design/mpnn_fr/ProteinMPNN/ca_model_weights/v_48_010.pt` |
| CA-only (ProteinMPNN) | 0.20 | `v_48_020.pt` | `/app/dl_binder_design/mpnn_fr/ProteinMPNN/ca_model_weights/v_48_020.pt` |

The filename suffix (`002`, `010`, `020`, `030`) is the **training-time** backbone coordinate noise (in hundredths of an Å), as in the upstream [ProteinMPNN](https://github.com/dauparas/ProteinMPNN) model names. **`--pmpnn_augment_eps`** is separate: it adds noise at inference only.

**HyperMPNN** weights are not baked into the image. You can download them from the [HyperMPNN GitHub repository](https://github.com/meilerlab/HyperMPNN) or with the convenience script `./models/download_hypermpnn_weights.sh`, then bind-mount the project `models/` directory (e.g. `-B ${projectDir}/models:/models` in Apptainer `runOptions`). Then use paths under **`/models/HyperMPNN/retrained_models/`**:

| Model family | Training noise (Å) | Checkpoint filename | `--pmpnn_weights` path (bind-mounted) |
|--------------|-------------------|---------------------|---------------------------------------|
| Hyper (HyperMPNN) | 0.02 | `v48_002_epoch240_hyper.pt` | `/models/HyperMPNN/retrained_models/v48_002_epoch240_hyper.pt` |
| Hyper (HyperMPNN) | 0.10 | `v48_010_epoch300_hyper.pt` | `/models/HyperMPNN/retrained_models/v48_010_epoch300_hyper.pt` |
| Hyper (HyperMPNN) | 0.20 | `v48_020_epoch300_hyper.pt` | `/models/HyperMPNN/retrained_models/v48_020_epoch300_hyper.pt` |
| Hyper (HyperMPNN) | 0.30 | `v48_030_epoch300_hyper.pt` | `/models/HyperMPNN/retrained_models/v48_030_epoch300_hyper.pt` |

Example (soluble 0.1 Å tier):

```bash
--pmpnn_weights="/app/dl_binder_design/mpnn_fr/ProteinMPNN/soluble_model_weights/v_48_010.pt"
```

See also [`examples/egfr-rfd-hypermpnn/`](https://github.com/Australian-Protein-Design-Initiative/nf-binder-design/tree/main/examples/egfr-rfd-hypermpnn) for HyperMPNN with a local bind mount.

## Design Filter Plugin System

The `--method rfd` and `--method rfd_partial` pipelines support custom metric calculation and filtering via plugins.

### Using Filters

Filtering backbone designs from RFdiffusion by radius of gyration (before passing to ProteinMPNN and AF2 initial guess):

```bash
--rfd_filters="rg<20"
```

Selecting AF2 initial guess designs for refolding by any of the af2ig scores (`pae_interaction`, `binder_aligned_rmsd`, `pae_binder`, `pae_target`, `plddt_binder`, `plddt_target`, `plddt_total`, `target_aligned_rmsd`), 
as well as size/shape scores (`rg`, `dmax`, `asphericity`, `approx_rh`).

```bash
--refold_filter="pae_interaction<=10;plddt_binder>=80"
```

### Available Filters

Filters are Python scripts in `bin/filters.d/`. Currently available:

- **rg** (radius of gyration) - in `bin/filters.d/rg.py`

![Rg theoretical curves](../images/Rg_theoretical_curves.png)

For typical small protein binder designs up to ~120 residues, `--rfd_filters="rg<=20"` is typically a good radius of gyration to filter out (non-globular) long extended helices.

### Creating Custom Filters

Create a new `.py` file in `bin/filters.d/` implementing two functions:

#### 1. `register_metrics() -> list[str]`

Returns list of metric names:

```python
def register_metrics() -> list[str]:
    return ["rg", "my_custom_score"]
```

#### 2. `calculate_metrics(pdb_files: list[str], binder_chains: list[str]) -> pd.DataFrame`

Calculates metrics and returns a DataFrame:

```python
def calculate_metrics(pdb_files: list[str], binder_chains: list[str]) -> pd.DataFrame:
    # Perform calculations
    # Return DataFrame with:
    #   - Index: design ID (PDB filename without .pdb)
    #   - Columns: metric names from register_metrics()
    return results_df
```

The `bin/filter_designs.py` script automatically discovers and calls plugins based on filter expressions.

## Examples

The [examples/](https://github.com/Australian-Protein-Design-Initiative/nf-binder-design/tree/main/examples) directory contains complete working examples for RFdiffusion workflows:

- `examples/pdl1-rfd`: binder design with RFdiffusion + ProteinMPNN + AlphaFold2 initial guess
- `examples/pdl1-rfd-partial`: partial diffusion of existing designs
- `examples/egfr-rfd-hypermpnn`: binder design with inverse folding using the HyperMPNN weights
