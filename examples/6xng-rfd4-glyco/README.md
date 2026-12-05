# 6XNG: RFD4-Proteina against a glycosylated three-chain target

The regression case for multi-chain refolding.

## The target

`6xng_design_target_glyco.cif` is the CD1d / beta2m / TCR-alpha junction of
[6XNG](https://www.rcsb.org/structure/6XNG), trimmed to the designable region and keeping
its three N-glycans:

| Chain | Content |
|---|---|
| A | CD1d, residues 6-180 |
| C | TCR-alpha, residues 1-114 |
| D | TCR-beta, residues 1-111 |
| E, F, G | N-glycans on Asn20, Asn42 and Asn165 (NAG-NAG, NAG-NAG, NAG-NAG-BMA) |

The CIF is written so that `label_asym_id` equals the author chain and `label_seq_id` equals
the author residue number for sugars as well as protein, which is what lets the contig name
glycan residues at all. `spec.yaml` explains the rest, including why each coordinate-group
selection has to be per chain and why the sugars cannot be left as atomized context.

## What this exercises

The contig preserves six chains and designs one:

```
BINDER:70-110, /0, A6-180, /0, C1-114, /0, D1-111, /0, E1-2, /0, F1-2, /0, G1-3
```

RFD4-Proteina's own inline OpenFold3 refold reproduces that assembly. The pipeline's
`REFOLD` used to carry a single target chain id from the contig derivation through to the
interface metrics, so it folded the binder against chain A alone and reported confidence,
RMSD and DockQ for a complex nobody designed - silently. See
`plans/refold-whole-target-structure.md`.

Running this should now give:

| File | Expected |
|---|---|
| `refold/input/targets.fasta` | three records (175, 113 and 111 residues), not one |
| `refold/input/target_chains.tsv` | `A`, `C`, `D` in record order |
| `refold/predictions/` | four chains per prediction, not two |
| the log | a warning naming chains E, F and G as left out |

The glycans are still absent from the refold: a FASTA cannot express a non-polymer entity.
Carrying them needs the folding spec work (phase 3 of the plan). The point of this run is
that they are now reported rather than dropped in silence.

## Running it

```bash
cd examples/6xng-rfd4-glyco
./run-m3-synbio.sh
```

Eight designs and a refold ceiling of two, against the production run's hundred. Override
`RUN`, `WORK` and `SLURM_ACCOUNT` to place the outputs elsewhere.

Chain ids are derived from the contig, not pinned with `--rfd4_target_chain`. Pinning that
flag to a single chain reproduces the old behaviour; pass `A,C,D` to name them explicitly.
