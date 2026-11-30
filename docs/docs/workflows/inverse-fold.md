# Inverse Fold Workflow

Inverse folding (`--method inverse_fold`) designs new amino acid sequences for one or more
input PDB backbones across one or more engines and weight variants, and optionally refolds
every designed sequence to measure RMSD (and measured DockQ in binder mode) back to the
input structure.

The reusable engine dispatch and adapter layer lives in
`subworkflows/local/inverse_fold.nf` (`INVERSE_FOLD`), so backbone-generation workflows
can compose against it directly without invoking `--method inverse_fold`.

## Engine registry

Select engines with `--inverse_fold_with` (comma-separated, default `proteinmpnn`):

| Engine | Short code | Parameter prefix | Status |
|---|---|---|---|
| `proteinmpnn` | `pmpnn` | `--pmpnn_*` | Implemented (`Kuhlman-Lab/proteinmpnn @ f24cc02`) |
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
`run/` so they load cleanly past upstream's hardcoded `MODEL_NAMES` allowlist; the true
checkpoint path is recorded in the `checkpoint` column of `inverse_fold_scores.tsv`
(the raw FASTA header still prints `model_name=v_48_020` for shadowed runs).

`--pmpnn_extra_args` is appended after the flags the process manages, and
`run_protein_mpnn.py` is argparse last-flag-wins, so setting `--model_name`, `--pdb_dir`,
`--out_folder` or `--design_specs_json` there would quietly load weights that do not match
the variant's publish directory. The workflow rejects those four at launch; use
`--pmpnn_model_name` or `--pmpnn_weights` to choose weights.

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
├── inverse_fold_scores.tsv        # all engines and variants, sorted by design_id
├── refold/                        # when --refold_with is set
│   ├── rmsd.tsv                   # binder-mode RMSD and DockQ vs input PDB
│   ├── rmsd_whole.tsv             # whole-structure-mode RMSD and TM-score vs input PDB
│   ├── rmsd/aligned/              # with --output_rmsd_aligned true
│   ├── fold_pulldown_scores.tsv   # binder-mode fold scores
│   ├── whole_fold_scores.tsv      # whole-structure-mode fold scores
│   ├── refold_sample_scores.tsv   # one row per sample, both modes
│   └── ...                        # standard refold stack outputs
└── combined_scores.tsv            # sample-level join of inverse_fold_scores + refold_sample_scores
```

Design IDs follow `<structure>__<code>-<variant>__<ix>` (for example
`complex__pmpnn-hyper-020__3`), where `<ix>` is the 1-based design index. With
`--fold_include_native true`, the native sequence is emitted once per input structure as
`<structure>__native` regardless of how many variants are run. That row is the input
structure's own sequence rather than a design, so its `engine`, `variant`, `checkpoint`
and `pmpnn_*` columns are left blank (`variant` reads `native`) instead of being filed
under whichever variant happened to emit it.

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
| **Binder mode** | Exactly **1 fixed target chain + 1 designed binder chain** (2 chains total) | `FOLD_PULLDOWN_CORE` (target MSA built once; `--target_msa` / `--create_target_msa` / `--create_binder_msa` supported) | Target-aligned binder RMSD, whole-complex RMSD, measured DockQ (`dockq`, `dockq_fnat`, `dockq_irmsd`, `dockq_lrmsd`, `interface_lddt`, `clash_count`), plus predicted interface confidence (`ipTM`, `ipSAE`, `pDockQ`) |
| **Whole-structure mode** | Monomers, all chains designable, or complexes with 3+ chains (multi-chain target or multi-chain binder) | `FOLD` subworkflow (`FOLD_COMPLEX`) | Whole-structure RMSD and TM-score (`COMPARE_WHOLE_STRUCTURE`); no DockQ |

- **Single shared target in binder mode:** `FOLD_PULLDOWN_CORE` forms `target x binder`, so
  all binder-mode input PDBs in one run must share the same fixed target sequence (verified
  automatically; differing targets fail with a clear message).
- **Measured DockQ vs predicted `pDockQ`:** `dockq` (from `bin/rmsd4all.py --dockq` via
  `peppr`, on by default via `--refold_dockq true`) is measured against the input PDB.
  `pdockq` / `pdockq2` (from `bin/ipsae.py`) are reference-free predictions derived from
  PAE and pLDDT. Both appear in `combined_scores.tsv`.
- **Refold engine parameters:** Because `--method inverse_fold` inherits
  `conf/refold_fold_stack.config`, engine batch-size and seed knobs use the `refold_`
  prefix (`--refold_boltz_batch_size`, `--refold_boltz_seed`, `--refold_rf3_*`,
  `--refold_esmfold2_*`, `--refold_chai1_*`, `--refold_openfold3_*`,
  `--refold_af3_batch_size`), with `--n_predictions 5` (1 sample per job) by default.
- **Mixing the two modes in one run is supported.** Mode is decided per input structure,
  so a run can hold both (a 2-chain complex with one designed chain alongside a monomer,
  say). The two fold paths publish side by side (`fold_pulldown_scores.tsv` and
  `whole_fold_scores.tsv`, `rmsd.tsv` and `rmsd_whole.tsv`) and are stacked on the union
  of their columns into one `refold_sample_scores.tsv` and one `combined_scores.tsv`.
- **Not wired in v1:** BindCraft PyRosetta interface scoring (`--refold_interface_scoring`)
  and separate binder-monomer refolding (`--refold_binder_monomer`) are not run by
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

Emits:

- `sequences`: `tuple(meta, complex_fasta)` with `meta` carrying `id`, `source_structure`,
  `source_pdb`, `engine`, `variant`, `checkpoint`, `n_chains`, `seq`, `binder_chain`,
  `target_chain`, and `refold_mode` (`'binder'` or `'whole'`).
- `binders`: `tuple(meta, binder_fasta)` single-chain binder FASTAs with `meta.seq` in
  binder mode (empty in whole-structure mode).
- `target`: single `tuple([id, seq], target_fasta)` in binder mode (empty in
  whole-structure mode).
- `scores`: path to merged `inverse_fold_scores.tsv`.
- `raw`: `tuple(meta, files)` engine native outputs.
