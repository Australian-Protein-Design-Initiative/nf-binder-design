# 6XNG: RFD4-Proteina against a glycosylated three-chain target

Example campaign exercising multi-chain and multi-entity refolding with N-glycans.

## Target structure

`6xng_design_target_glyco.cif` is the CD1d / beta2m / TCR-alpha junction of
[6XNG](https://www.rcsb.org/structure/6XNG), trimmed to the designable region
with its three N-glycans preserved:

| Chain | Content |
|---|---|
| A | CD1d, residues 6-180 |
| C | TCR-alpha, residues 1-114 |
| D | TCR-beta, residues 1-111 |
| E, F, G | N-glycans on Asn20, Asn42, and Asn165 (NAG-NAG, NAG-NAG, NAG-NAG-BMA) |

In the prepared mmCIF, `label_asym_id` matches the author chain and
`label_seq_id` matches the author residue number for both protein and glycan
chains so contig residue selections apply directly. See `spec.yaml` for the
per-chain coordinate-group and hotspot conditioning setup.

## Workflow behaviour

The contig preserves six chains (three protein, three glycan) and designs one binder:

```
BINDER:70-110, /0, A6-180, /0, C1-114, /0, D1-111, /0, E1-2, /0, F1-2, /0, G1-3
```

Key outputs under `results-6xng-rfd4-glyco/rfd4_proteina/refold/`:

| File | Expected |
|---|---|
| `input/targets.fasta` | Three protein records (175, 113, and 111 residues) |
| `input/target_chains.tsv` | `A`, `C`, `D` in record order |
| `input/refold_spec.json` | Full assembly with the 3 N-glycans and 7 covalent bonds (3 Asn-NAG bonds inherited via `--refold_bonds_from`) |
| `input/refold_spec_bond_check.json` | Zero errors (Asn-NAG bonds on `A:15`, `A:37`, `A:160`) |
| `input/dropped_chains.txt` | Empty for spec-capable engines (`esmfold2`, `af3`, `protenix`, `chai1`, `boltz`, `rf3`) |
| `predictions/complex/` | Seven chains per prediction (3 target proteins, 1 binder, 3 N-glycans; per-sugar chains for `rf3`) |
| `refold_scores.tsv` | Binder-specific `iptm_binder`, `ipsae`, and `ipsae2` |

## Running

```bash
cd examples/6xng-rfd4-glyco
./run-m3-synbio.sh
```

Generates 8 designs and refolds the top 2 with `esmfold2`. Override `RUN`,
`WORK`, and `SLURM_ACCOUNT` to change paths or allocation. Chain IDs are
derived automatically from the contig; `--rfd4_target_chain` and
`--rfd4_binder_chain` do not need to be set.
