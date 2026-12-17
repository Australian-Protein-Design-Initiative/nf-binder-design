# Example configurations

Runnable examples for each `--method`, using tracked `run*.sh` scripts in this directory.
Each example is set up for short test runs on a local GPU workstation; adjust design counts, batch sizes, and `nextflow.config` for production or HPC (SLURM).

Run scripts from the example directory, e.g. `cd examples/pdl1-rfd && ./run-local-simple.sh`.

Workflow documentation: https://australian-protein-design-initiative.github.io/nf-binder-design/

## RFdiffusion (`--method rfd`)

### `pdl1-rfd`

PD-L1 binder design: RFdiffusion → ProteinMPNN → AlphaFold2 initial guess → optional Boltz-2 refolding.

| Script | Description |
|--------|-------------|
| `run-local-simple.sh` | Minimal local run |
| `run-local-full.sh` | Additional filters, refolding, and reporting options |
| `run-dual-gpu.sh` | Local run with dual-GPU `nextflow.config` |
| `run-local-full-dual-gpu.sh` | Full options with dual-GPU config |
| `run-m3-full.sh` | SLURM/M3-style run with refold, filters, and FoldSeek |

### `pdl1-rfd-partial`

Partial diffusion refinement of existing binder designs (`--method rfd_partial`).

| Script | Description |
|--------|-------------|
| `run-local.sh` | Local partial diffusion with refolding options |
| `run-dual-gpu.sh` | Dual-GPU local run |

### `egfr-rfd-hypermpnn`

EGFR binder design using HyperMPNN weights for inverse folding.

| Script | Description |
|--------|-------------|
| `run.sh` | Local run |
| `run-dual-gpu.sh` | Dual-GPU local run |

## RFdiffusion3 (`--method rfd3`)

### `pdl1-rfd3`

PD-L1 binder design with RFDiffusion3 → MPNN → RosettaFold3.

| Script | Description |
|--------|-------------|
| `run-local-simple.sh` | Params mode (`--contigs`, `--hotspot_res`) |
| `run-local-config.sh` | Config-file mode (`--rfd3_config`) |
| `run-local-full.sh` | Extended options (refold, filters, etc.) |
| `run-dual-gpu.sh` | Dual-GPU local run |

## RFD4-Proteina (`--method rfd4_proteina`)

### `pdl1-rfd4-proteina`

PD-L1 binder design with RFD4-Proteina sequence-structure co-design.

| Script | Description |
|--------|-------------|
| `run-local-simple.sh` | Params mode (`--contigs`, `--hotspot_res`) |
| `run-local-simple-dual-gpu.sh` | The params-mode run spread across two local GPUs |
| `run-local-config.sh` | Config-file mode (`--rfd4_config`) |
| `run-local-refold-engines.sh` | Refold scoring across several engines (`--refold_with`), selected on the inline `rfd4_*` metrics |
| `run-local-refold-engines-dual-gpu.sh` | The refold-engines run spread across two local GPUs |
| `run-smoke.sh` | Fastest check that the container and GPU work |

### `6xng-rfd4-glyco`

RFD4-Proteina against a glycosylated three-chain target (6XNG CD1d / beta2m / TCR-alpha with three N-glycans) and multi-entity refolding.

| Script | Description |
|--------|-------------|
| `run-m3-synbio.sh` | SLURM/M3 synbio run with `--refold_with esmfold2` and `--refold_bonds_from` |

## BindCraft (`--method bindcraft`)

### `pdl1-bindcraft`

PD-L1 protein binder design.

| Script | Description |
|--------|-------------|
| `run.sh` | Local run |
| `run-gpu0.sh` | Pin to GPU 0 |
| `run-dual-gpu.sh` | Dual-GPU local run |
| `run-m3.sh` | SLURM/M3 example |

### `egfr-bindcraft`

EGFR binder design.

| Script | Description |
|--------|-------------|
| `run.sh` | Local run |
| `run-dual-gpu.sh` | Dual-GPU local run |

### `mdm2-bindcraft-peptide`

Peptide binder design for MDM2 (based on [Filus et al., 2025](https://doi.org/10.1101/2025.07.23.666285)).

| Script | Description |
|--------|-------------|
| `run.sh` | Local run |
| `run-dual-gpu.sh` | Dual-GPU local run |

## BindCraft2 (`--method bc2`)

### `pdl1-bc2`

PD-L1 binder design with BindCraft2. Same target as `pdl1-bindcraft`, so the two methods can be compared.

| Script | Description |
|--------|-------------|
| `run.sh` | Params mode, local run |
| `run-config.sh` | Config mode (`--bc2_config campaign.json`) |
| `run-vhh.sh` | Humanised VHH campaign (`--bc2_modality VHH --bc2_humanize`) |
| `run-dual-gpu.sh` | Dual-GPU local run |

### `pdl1-bc2-mini`

Smoke test: four trajectories at the default stage budget. Small enough to be a quick check that the method runs end to end, but too small a sample to read anything into the accept rate.

| Script | Description |
|--------|-------------|
| `run.sh` | Single-GPU local run |
| `run-dual-gpu.sh` | Dual-GPU local run |

### `bindcraft2-vhh`

Humanised VHH (nanobody) design against PD-L1, via `--bc2_modality VHH --bc2_humanize`. Also shows a config-mode run against BindCraft2's shipped `hPDL1` target, where no structure is staged at all.

| Script | Description |
|--------|-------------|
| `run.sh` | Params mode, single-GPU local run |
| `run-dual-gpu.sh` | Dual-GPU local run |
| `run-config.sh` | Config mode using the shipped `hPDL1` target preset |

## Germinal (`--method germinal`)

### `pdl1-germinal`

PD-L1 VHH (nanobody) design with Protenix structure prediction and AbLang; combined Hydra config in `configs/pdl1_vhh.yaml`.

| Script | Description |
|--------|-------------|
| `run.sh` | Local run |
| `run-dual-gpu.sh` | Dual-GPU local run |

## BoltzGen (`--method boltzgen`)

### `pdl1-boltzgen`

PD-L1 protein binder (`protein-anything`) with optional FoldSeek.

| Script | Description |
|--------|-------------|
| `run-local.sh` | Local run |

### `boltzgen-protein`

Protein binder against 1G13 (`protein-anything`).

| Script | Description |
|--------|-------------|
| `run-local.sh` | Local run |
| `run-local-dual-gpu.sh` | Dual-GPU local run |
| `run-filter.sh` | Run with custom filtering |

### `boltzgen-cyclic-peptide`

Cyclic peptide binder against 2VSM (`peptide-anything`).

| Script | Description |
|--------|-------------|
| `run-local.sh` | Local run |
| `run-local-dual-gpu.sh` | Dual-GPU local run |

### `boltzgen-small-molecule-binder`

Small-molecule binder for PFOA (`protein-small_molecule`).

| Script | Description |
|--------|-------------|
| `run-local.sh` | Local run |
| `run-dual-gpu.sh` | Dual-GPU local run |

### `boltzgen-nanobody`

Nanobody binder design (`nanobody-anything`).

| Script | Description |
|--------|-------------|
| `run-local.sh` | Local run |

## Fold Pulldown (`--method fold_pulldown`)

### `fold-pulldown`

Mosaic Multispecifics binders × PD-L1 + IL-7Ra; ColabFold remote MSA; all fold engines.

| Script | Description |
|--------|-------------|
| `run-m3.sh` | SLURM/M3 run |
| `run-local.sh` | Local GPU run |

## Fold (`--method fold`)

### `fold` / `fold-multimer`

Multi-method structure prediction (AF2 / Boltz / RF3 / Protenix). See each example's README.

## Inverse Fold (`--method inverse_fold`)

### `inverse-fold`

Redesign a de novo PD-L1 binder complex (`pdl1_binder.pdb`: chain A binder, chain B PD-L1) with ProteinMPNN variants (SolubleMPNN, HyperMPNN) and optional refolding + RMSD/DockQ.

| Script | Description |
|--------|-------------|
| `run-local.sh` | Local CPU multi-variant sequence design with probability heatmaps |
| `run-local-refold.sh` | Local multi-variant sequence design + Boltz-2 refold and RMSD/DockQ |
| `run-m3.sh` | SLURM/M3 run with Boltz-2 refold |

