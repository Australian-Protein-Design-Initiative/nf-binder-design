# Inverse Fold example (`--method inverse_fold`)

Minimal runnable examples for `--method inverse_fold` using
`input/pdl1_binder.pdb`, a de novo PD-L1 binder complex (copied from
`examples/pdl1-rfd-partial/input/design_ppi_UgJHonm_0_dldesign_0_cycle1_mpnn0_af2pred.pdb`):

- Chain `A`: 115 aa designed binder (residues 1-115)
- Chain `B`: 115 aa PD-L1 target (residues 116-230)

## Scripts

Run from this directory (`cd examples/inverse-fold`):

| Script | Description |
|--------|-------------|
| `./run-local.sh` | Redesign chain `A` with SolubleMPNN (`soluble-48-020`) and HyperMPNN (`hyper-020`), 4 sequences each, with probability heatmaps and native control (CPU-only, no refold) |
| `./run-local-refold.sh` | Same multi-variant redesign plus Boltz-2 refolding (`--refold_with boltz`), computing target-aligned binder RMSD and measured DockQ |
| `./run-m3.sh` | SLURM/M3 run with SolubleMPNN + HyperMPNN and Boltz-2 refold using remote ColabFold MSA |

Extra Nextflow CLI flags can be appended to any script, e.g.:

```bash
./run-local.sh --pmpnn_num_seq_per_target 8
./run-local-refold.sh --refold_with boltz,rf3
```

## Outputs

- `results/inverse-fold/proteinmpnn/<variant>/` - ProteinMPNN FASTA, probability
  `.npz`, and heatmap `.png`, with the generated residue spec in `config/`
- `results/inverse-fold/inverse_fold_scores.tsv` - merged per-design sequence
  and score table
- `results-refold/inverse-fold/refold/` - refold predictions, `rmsd.tsv`, and
  `refold_sample_scores.tsv` (when `--refold_with` is set)
- `results-refold/inverse-fold/combined_scores.tsv` - per-sample table joining
  inverse-fold metadata and refold confidence / RMSD / DockQ metrics
