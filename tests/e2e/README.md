# End-to-End Tests (`tests/e2e`)

Minimal GPU regression tests kept separate from `tests/bin/` and `nf-test` compilation checks because they run full design and refolding containers on GPU nodes.

Each `<case>/` directory contains:
- Minimal trimmed input structure(s) (`.cif`) and design spec (`spec*.yaml` / `spec*.json`)
- `run.sh`: runner accepting environment overrides (`CONFIG`, `OUTDIR`, `WORKDIR`, `SLURM_ACCOUNT`, `AF3_MODEL_DIR`, plus case-specific overrides: `METHOD` and `REFOLD_WITH` in `1lat_dna_multichain` and `multichain_refold_pipelines`; `REFOLD_WITH` in `6xng_glyco`; `MODE` and `METHODS` in `fold_assembly`; `CASE` and `METHODS` in `pdb_traps`) and extra `nextflow run` arguments
- `verify.py`: `unittest` + `gemmi` verification script accepting positional `<outdir>` and case-specific flags (`--method` / `--engines` for `1lat_dna_multichain` and `multichain_refold_pipelines`; `--engines` for `6xng_glyco`; `--mode` / `--engines` for `fold_assembly`; `--case` / `--engines` for `pdb_traps`) to check published outputs (spec entities, zero bond-check errors, complex and monomer predicted CIF chain IDs, sequences, nucleic acids, ligands, glycans, covalent bond distances, and score tables including `iptm_binder`, `ipsae2`, and `seed`)

## Cases

| Case | Target features | Workflows / engines |
|---|---|---|
| `1lat_dna_multichain` | Homodimer (`A,B`) + dsDNA (`C,D`) + `ZN` (`E..H`) + 2-chain binder | `rfd4_proteina`, `rfd3`; default `esmfold2,esmfold2_fast,af3,protenix,openfold3` |
| `6xng_glyco` | 3-chain target (`A,C,D`) + 3 N-glycans (`E,F` NAG-NAG, `G` NAG-NAG-BMA) + `V8P` glycolipid (`I`) + inherited Asn-NAG bonds | `rfd4_proteina`; default `esmfold2,esmfold2_fast,af3,protenix,openfold3` (`openfold3` drops glycans via `--refold_drop_unsupported_entities` and keeps `V8P`) |
| `fold_assembly` | 6XNG 3-chain + 3 N-glycans + `V8P` mmCIF assembly (plus 2 binders in `fold_pulldown` mode) | `fold`, `fold_pulldown`; default `esmfold2_fast,boltz,chai1,rf3,openfold3` (supports `af3`, `protenix`) |
| `pdb_traps` | Real crystal PDB traps: `6GSG` (`SEP` PTM + 7-sugar branched N-glycan + `CU`/`RCO` + 3 disulphides + altconfs + missing loop), `7ZKM` (`L,H` + dsDNA + N-glycan + `0G6`/`JL0`/`JKR`/`K` + auth/label chain mismatch + missing loops), `1FZJ` (pMHC + 8-aa `P` peptide + `CSO` + fucosylated glycan + 146 altconfs) | `fold`; `6GSG` and `7ZKM` test 7 engines (`esmfold2_fast,af3,protenix,boltz,rf3,openfold3,chai1`), `1FZJ` tests `esmfold2_fast,boltz` |
| `multichain_refold_pipelines` | 1LAT protein homodimer (`A` 71 aa, `B` 74 aa; plus 45 aa poly-Ala binder for `rfd_partial`) and 6XNG TCR C/D heterodimer (`A` 113 aa, `B` 111 aa) for `bindcraft` | `rfd`, `rfd_partial`, `bindcraft`, `germinal`; default `esmfold2_fast,boltz,openfold3` |

`chai1`, `boltz`, and `rf3` also support the folding spec, and both verifiers check their outputs when included in `REFOLD_WITH`:

```bash
REFOLD_WITH=openfold3,chai1,boltz,rf3 ./tests/e2e/6xng_glyco/run.sh
```

They are omitted from the default list to limit GPU runtime.

Note: `tests/e2e/6xng_glyco/6xng_design_target_glyco.cif` includes the `V8P` glycolipid (chain `I`) in addition to the three N-glycans present in `examples/6xng-rfd4-glyco/6xng_design_target_glyco.cif`, so the e2e test exercises single-CCD ligand retention alongside multi-CCD glycan dropping in `openfold3`.

## Running and verifying

```bash
# 1. Run a case (example on M3)
OUTDIR=/scratch/$USER/e2e-6xng \
WORKDIR=/scratch/$USER/work-e2e-6xng \
CONFIG=conf/platforms/m3.config \
./tests/e2e/6xng_glyco/run.sh

# 2. Verify outputs using nf-binder-design-utils (contains gemmi) or uv
singularity exec nf-binder-design-utils_0.1.11.sif \
  python3 tests/e2e/6xng_glyco/verify.py /scratch/$USER/e2e-6xng

# Or locally via uv (installs gemmi in an isolated env)
uv run tests/e2e/1lat_dna_multichain/verify.py --method rfd4_proteina /path/to/outdir
```
