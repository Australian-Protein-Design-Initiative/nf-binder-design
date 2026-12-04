# Inverse Fold Workflow

Inverse folding (`--method inverse_fold`) designs new amino acid sequences for one or more
input PDB backbones across one or more engines and weight variants, and optionally refolds
every designed sequence to measure RMSD (and measured DockQ in binder mode) back to the
input structure.

The reusable engine dispatch and adapter layer is defined in
`subworkflows/local/inverse_fold.nf` (`INVERSE_FOLD`), so backbone-generation workflows
can invoke it directly without running `--method inverse_fold`.

## Engine registry

Select engines with `--inverse_fold_with` (comma-separated, default `proteinmpnn`):

| Engine | Short code | Parameter prefix | Status |
|---|---|---|---|
| `proteinmpnn` | `pmpnn` | `--pmpnn_*` | Implemented (`Kuhlman-Lab/proteinmpnn @ f24cc02`) |
| `rfd4_proteina` | `rfd4` | `--rfd4if_*` | Implemented (`RFD4-Proteina`, `generation=inverse_folding`) |
| `ligandmpnn` | `lmpnn` | `--lmpnn_*` | Reserved (not yet implemented) |
| `boltzgen_if` | `bzgnif` | `--bzgnif_*` | Reserved (not yet implemented) |

> **Note on `--pmpnn_*` parameters:** `--method rfd` (dl_binder_design ProteinMPNN) and
> `--method rfd3` (rc-foundry MPNN) also use `--pmpnn_*` flags with slightly different
> meanings. Under `--method inverse_fold`, flags map 1:1 onto `Kuhlman-Lab/proteinmpnn`'s
> own `generate_json.py` and `run_protein_mpnn.py` flags (for example `--pmpnn_sampling_temp`
> rather than `--pmpnn_temperature`).

> **Side-chain packing:** `Kuhlman-Lab/proteinmpnn` writes designed sequences (`.fasta`),
> averaged probability tables (`.npz` / `.png`), and optional AF2 `.csv` files only. It
> has no side-chain packer; packed structures would come from a future `ligandmpnn` engine.

### RFD4-Proteina (`--inverse_fold_with rfd4_proteina`)

`rfd4-generate generation=inverse_folding` keeps the input backbone fixed and resamples
sequence and side chains. Because it runs partial diffusion with zero backbone noise, each
design is written as a CIF structure from which the pipeline extracts the sequence.

Differences from the ProteinMPNN engine:

- Requires a GPU and is much slower per sequence: `--pmpnn_num_seq_per_target 100` takes
  seconds, whereas `--rfd4if_n_designs 100` is an overnight job.
- Uses a single inference model (`nvidia/RFD4-Proteina`) with no weight presets. Outputs
  are written to `inverse-fold/rfd4_proteina/` under the variant label `default`.
- Reads mmCIF only, so `--input_pdbs` is converted first with
  `bin/rfd4_proteina/pdb_to_rfd4_cif.py`, preserving chain IDs and residue numbering.
- Publishes the generated CIF structures alongside the FASTAs, keeping both the predicted
  coordinates and the sequence.

| Parameter | Default | Notes |
|---|---|---|
| `--rfd4if_design_chains` | `''` (every chain) | Chain ID(s) to redesign, e.g. `B` or `A,B` |
| `--rfd4if_n_designs` | `1` | Designs per input structure (`num_replicates`) |
| `--rfd4if_batch_size` | `1` | Designs sampled in parallel on the GPU |
| `--rfd4if_seed` | `0` | Random seed |
| `--rfd4if_omit_cys` | `true` | `C_SEQ_PROB_CYS 0.0` on designed chains, matching the ProteinMPNN `CX` default |
| `--rfd4if_tsr_k` | container default (`4`) | Sequence temperature; **lower is hotter** |
| `--rfd4if_tsr_sigma` | container default (`12`) | Secondary control over when sharpening takes effect |
| `--rfd4if_nsteps` | container default (`60`) | Integration steps |
| `--rfd4if_recycle_strategy` | `medium/flat` | Trunk recycle schedule the upstream guide uses for inverse folding |
| `--rfd4if_compile_lengths` | `true` | `false` runs the trunk eagerly, skipping the `torch.compile` warm-up |
| `--rfd4if_num_workers` | `0` | Dataloader workers |
| `--rfd4if_extra_args` | `''` | Extra Hydra `key=value` overrides passed to `rfd4-generate` |

The inline metrics group is disabled (`~metrics`) because this workflow refolds designs
with `--refold_with` instead of RFD4-Proteina's built-in oracle.

!!! warning "Partial redesign relies on a soft condition"

    `--rfd4if_design_chains B` adds a `C_SEQ` condition to fix the sequence of all other
    chains. Upstream documents `generation=inverse_folding` for redesigning all chains
    in the input and does not specify whether `C_SEQ` is enforced in this mode; `C_SEQ`
    is also a soft model condition, not a hard output constraint. After generation, the
    adapter compares each design's pinned chains against the input and **fails the task**
    if any pinned residue changed. Leave `--rfd4if_design_chains` unset to redesign every
    chain.

## Quick start

Redesign chain `B` of a two-chain binder-target PDB using the default ProteinMPNN
(`v_48_020`) checkpoint:

```bash
nextflow run main.nf \
  --method inverse_fold \
  --input_pdbs 'input/*.pdb' \
  --pmpnn_design_chains B \
  --pmpnn_num_seq_per_target 8 \
  --outdir results \
  -profile local
```

Fan out across multiple weight variants (`soluble` and `hyper` at 0.20 A noise) and refold
every design with Boltz-2, computing RMSD and measured DockQ against the input complex:

```bash
nextflow run main.nf \
  --method inverse_fold \
  --input_pdbs input/complex.pdb \
  --pmpnn_design_chains B \
  --pmpnn_preset soluble,hyper \
  --pmpnn_weights_noise 020 \
  --pmpnn_num_seq_per_target 8 \
  --refold_with boltz \
  --outdir results \
  -profile local
```

Inverse fold chain `B` with RFD4-Proteina instead, refolding each design with Boltz-2:

```bash
nextflow run main.nf \
  --method inverse_fold \
  --input_pdbs input/complex.pdb \
  --inverse_fold_with rfd4_proteina \
  --rfd4if_design_chains B \
  --rfd4if_n_designs 8 \
  --rfd4if_batch_size 4 \
  --refold_with boltz \
  --outdir results \
  -profile local
```

Both engines can run in one job, and their designs are scored in the same tables:

```bash
nextflow run main.nf \
  --method inverse_fold \
  --input_pdbs input/complex.pdb \
  --inverse_fold_with proteinmpnn,rfd4_proteina \
  --pmpnn_design_chains B --pmpnn_num_seq_per_target 8 \
  --rfd4if_design_chains B --rfd4if_n_designs 8 \
  --outdir results \
  -profile local
```

## Weight presets and variant fan-out

All four weight selectors (`--pmpnn_preset`, `--pmpnn_weights_noise`,
`--pmpnn_model_name`, `--pmpnn_weights`) are unset by default; when none are set, the
workflow falls back to `vanilla` + `020` (`v_48_020.pt`). Pass only one selector group per
run. The variant label names the weight family in full and is what the per-variant publish
directory and the design IDs are built from; `--pmpnn_model_name s_48_020` and
`--pmpnn_preset soluble --pmpnn_weights_noise 020` both resolve to `soluble-48-020`:

| Preset (`--pmpnn_preset`) | Checkpoint | Valid `--pmpnn_weights_noise` | Variant label |
|---|---|---|---|
| `vanilla` (default) | `/weights/ProteinMPNN/v_48_<n>.pt` | `002`, `010`, `020`, `030` | `vanilla-48-<n>` |
| `soluble` | `/weights/ProteinMPNN/s_48_<n>.pt` | `002`, `010`, `020`, `030` | `soluble-48-<n>` |
| `ca` | `/weights/ProteinMPNN/ca_48_<n>.pt` | `002`, `010`, `020` | `ca-48-<n>` |
| `hyper` | `/weights/HyperMPNN/v48_<n>_epoch<e>_hyper.pt` (`002`: `epoch240`, others: `epoch300`) | `002`, `010`, `020`, `030` | `hyper-<n>` |
| `--pmpnn_weights [label=]<path>` | Arbitrary external all-atom `.pt` checkpoint | n/a | `label` or sanitised stem |

Passing comma lists to `--pmpnn_preset` and `--pmpnn_weights_noise` runs their cartesian
product (for example `--pmpnn_preset soluble,hyper --pmpnn_weights_noise 010,020` runs 4
variants). `hyper` and `--pmpnn_weights` use an automatic per-task shadow copy of
`run/` to bypass upstream's hardcoded `MODEL_NAMES` allowlist; the actual checkpoint path
is recorded in the `checkpoint` column of `inverse_fold_scores.tsv` (the raw FASTA header
still prints `model_name=v_48_020` for shadowed runs).

`--pmpnn_extra_args` is appended after the managed flags. Because `run_protein_mpnn.py`
uses last-flag-wins argparse parsing, passing `--model_name`, `--pdb_dir`, `--out_folder`
or `--design_specs_json` in `--pmpnn_extra_args` would override weights without matching
the variant's publish directory. The workflow rejects those four flags at launch; use
`--pmpnn_model_name` or `--pmpnn_weights` to select weights.

## Output layout and design IDs

```text
results/inverse-fold/
├── proteinmpnn/                   # single variant
│   └── <variant>/                 # when 2+ variants are selected
│       ├── <name>.fasta
│       ├── <name>.npz             # with --pmpnn_dump_probs true
│       ├── <name>.png             # with --pmpnn_dump_probs true
│       ├── <name>.csv             # with --pmpnn_af2_formatted_output true
│       └── config/<name>_res_specs.json
├── rfd4_proteina/                 # with --inverse_fold_with rfd4_proteina
│   ├── <name>.fasta               # sequences read back out of the structures
│   ├── cifs/<name>_b0_<n>.cif     # the generated structures, one per design
│   └── config/<name>_rfd4_if.json # the condition spec rfd4-generate was given
├── inverse_fold_scores.tsv        # all engines and variants, sorted by design_id
├── refold/                        # when --refold_with is set
│   ├── rmsd.tsv                   # binder-mode RMSD and DockQ vs input PDB
│   ├── rmsd_whole.tsv             # whole-structure-mode RMSD and TM-score vs input PDB
│   ├── rmsd/aligned/              # with --refold_output_rmsd_aligned true
│   ├── fold_pulldown_scores.tsv   # binder-mode fold scores
│   ├── whole_fold_scores.tsv      # whole-structure-mode fold scores
│   ├── refold_sample_scores.tsv   # one row per sample, both modes
│   └── ...                        # standard refold stack outputs
└── combined_scores.tsv            # sample-level join of inverse_fold_scores + refold_sample_scores
```

Design IDs follow `<structure>__<code>-<variant>__<ix>` (for example
`complex__pmpnn-hyper-020__3`), where `<ix>` is the 1-based design index. With
`--fold_include_native true`, the native sequence is emitted once per input structure as
`<structure>__native` regardless of how many variants are run. Because that row is the
input sequence, `variant` is set to `native` and `engine`, `checkpoint`, and
engine-specific columns are left blank.

`inverse_fold_scores.tsv` uses one shared schema across engines (`design_id`,
`source_structure`, `engine`, `variant`, `checkpoint`, `sample`, `n_chains`, `chains`,
`chain_lengths`, `binder_chain`, `target_chain`, `sequence`) plus engine-specific columns:
`pmpnn_score`, `pmpnn_seq_recovery`, `pmpnn_temperature`, and `pmpnn_model_name` for
ProteinMPNN, and `rfd4_design_cif` for RFD4-Proteina. Unused columns are left blank.

## Sequence count rule

Upstream computes `NUM_BATCHES = num_seq_per_target // batch_size` and emits
`len(sampling_temp) * NUM_BATCHES * batch_size` sequences per job. The pipeline errors at
launch if `--pmpnn_batch_size > --pmpnn_num_seq_per_target` and warns if
`--pmpnn_num_seq_per_target` is not evenly divisible by `--pmpnn_batch_size`.
`--pmpnn_sampling_temp` accepts a space-separated string (e.g. `'0.1 0.2'`) and loops
inside one task.

`--pmpnn_global_omit_AAs` defaults to `CX`, so designed positions get no cysteines, as in
the ProteinMPNN step of `--method rfd`. Pass `--pmpnn_global_omit_AAs X` to allow them
(keep `X` in the list whatever else is omitted).

## Optional refolding (`--refold_with`) and two modes

Refolding is controlled by `--refold_with` (off by default) and uses the shared
design-workflow refold stack (`conf/refold.config` and `conf/refold_fold_stack.config`):

| Mode | Trigger | Folding path | Comparisons vs input PDB |
|---|---|---|---|
| **Binder mode** | Exactly **1 fixed target chain + 1 designed binder chain** (2 chains total) | `FOLD_PULLDOWN_CORE` (target MSA built once; `--refold_target_msa` / `--refold_create_target_msa` / `--refold_create_binder_msa` supported) | Target-aligned binder RMSD, whole-complex RMSD, measured DockQ (`dockq`, `dockq_fnat`, `dockq_irmsd`, `dockq_lrmsd`, `interface_lddt`, `clash_count`), plus predicted interface confidence (`ipTM`, `ipSAE`, `pDockQ`) |
| **Whole-structure mode** | Monomers, all chains designable, or complexes with 3+ chains (multi-chain target or multi-chain binder) | `FOLD` subworkflow (`FOLD_COMPLEX`) | Whole-structure RMSD and TM-score (`COMPARE_WHOLE_STRUCTURE`); no DockQ |

- In binder mode, `FOLD_PULLDOWN_CORE` forms `target x binder`, so all binder-mode input
  PDBs in a run must share the same fixed target sequence (validated automatically;
  mismatched targets fail with an error).
- `dockq` (from `bin/rmsd4all.py --dockq` via `peppr`, enabled by default with
  `--refold_dockq true`) is measured against the input PDB, whereas `pdockq` and `pdockq2`
  (from `bin/ipsae.py`) are reference-free predictions from PAE and pLDDT. Both appear in
  `combined_scores.tsv`.
- Because `--method inverse_fold` inherits `conf/refold_fold_stack.config`, engine
  batch-size and seed parameters use the `refold_` prefix (`--refold_boltz_batch_size`,
  `--refold_boltz_seed`, `--refold_rf3_*`, `--refold_esmfold2_*`, `--refold_chai1_*`,
  `--refold_openfold3_*`, `--refold_af3_batch_size`), with `--refold_n_predictions 5`
  (1 sample per job) by default.
- A single run can mix binder-mode and whole-structure-mode inputs (for example, a 2-chain
  complex alongside a monomer) because mode is chosen per input structure. Both fold paths
  publish side by side (`fold_pulldown_scores.tsv` and `whole_fold_scores.tsv`, `rmsd.tsv`
  and `rmsd_whole.tsv`) and are concatenated on the union of their columns into
  `refold_sample_scores.tsv` and `combined_scores.tsv`.
- BindCraft PyRosetta interface scoring (`--refold_interface_scoring`) and separate
  binder-monomer refolding (`--refold_binder_monomer`) are not wired in v1 of
  `--method inverse_fold`.

## Subworkflow interface (`subworkflows/local/inverse_fold.nf`)

Backbone-generation workflows can call `INVERSE_FOLD` directly:

```groovy
include { INVERSE_FOLD } from '../subworkflows/local/inverse_fold'

INVERSE_FOLD(
    ch_structures,   // tuple(meta, pdb) where meta.id is the structure id
    variants,        // List<Map> from inverseFoldVariants() or constructed directly
    binder_chain,    // String or false (false = infer from design spec)
    target_chain,    // String or false (false = remaining fixed chain)
    target_id,       // String FASTA header id for the target in binder mode
    publish_label,   // String output namespace ('' -> 'inverse-fold')
)
```

Each variant map specifies an engine and its job settings. `inverseFoldVariants()` builds
these maps from `--pmpnn_*` and `--rfd4if_*`, or callers can construct them directly. An
`rfd4_proteina` entry looks like:

```groovy
[
    engine       : 'rfd4_proteina',
    code         : 'rfd4',
    variant      : 'default',
    checkpoint   : 'nvidia/RFD4-Proteina',
    design_chains: 'B',      // '' redesigns every chain
    omit_cys     : true,
    n_designs    : 8,
    batch_size   : 4,
    seed         : 0,
    hydra_args   : 'recycle_strategy=medium/flat',
]
```

Emits:

- `sequences`: `tuple(meta, complex_fasta)` where `meta` includes `id`, `source_structure`,
  `source_pdb`, `engine`, `variant`, `checkpoint`, `n_chains`, `seq`, `binder_chain`,
  `target_chain`, and `refold_mode` (`'binder'` or `'whole'`).
- `binders`: `tuple(meta, binder_fasta)` single-chain binder FASTAs with `meta.seq` in
  binder mode (empty in whole-structure mode).
- `target`: single `tuple([id, seq], target_fasta)` in binder mode (empty in
  whole-structure mode).
- `scores`: path to merged `inverse_fold_scores.tsv`.
- `raw`: `tuple(meta, files)` engine native outputs.
