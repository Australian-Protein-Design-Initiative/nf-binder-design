# nf-binder-design

[![DOI](https://zenodo.org/badge/921968505.svg)](https://doi.org/10.5281/zenodo.16809704) | [![Documentation](https://img.shields.io/badge/docs-online-blue)](https://australian-protein-design-initiative.github.io/nf-binder-design/)

Nextflow pipelines for _de novo_ protein binder design.

![RFdiffusion workflow](docs/docs/images/rfd-workflow.png)

- RFdiffusion → ProteinMPNN → AlphaFold2 initial guess → optional multi-engine refolding (`--refold_with`)
- RFdiffusion3 → MPNN → RosettaFold3 → optional multi-engine refolding (`--refold_with`)
- RFD4-Proteina (sequence-structure co-design) → optional multi-engine refolding (`--refold_with`)
- RFdiffusion Partial Diffusion → optional multi-engine refolding (`--refold_with`)
- BindCraft (in parallel across multiple GPUs) → optional multi-engine refolding (`--refold_with`)
- BindCraft2 (in parallel across multiple GPUs)
- Germinal (antibody/nanobody design in parallel across multiple GPUs) → optional multi-engine refolding (`--refold_with`)
- BoltzGen (design protein and peptide binders in parallel across multiple GPUs)
- Inverse Fold (`--method inverse_fold`) - ProteinMPNN variant redesign of existing binder complexes with optional refolding
- Fold (`--method fold`) - multi-method structure prediction (AF2, Boltz-2, RF3, Protenix, AlphaFold3, OpenFold3, Chai-1, ESMFold2, ESMFold2-Fast) for FASTA monomers, multimers, and mmCIF assemblies with shared MSAs and EnGens clustering
- Fold Pulldown (`--method fold_pulldown`) - multi-model target × binder co-folding (FASTA or mmCIF assemblies) and cross-engine score summary

----

> ⚠️ Note: Components of these workflows use RFdiffusion and BindCraft, which depend on PyRosetta/Rosetta, which is free for non-commercial use. Commercial use requires a paid license agreement with University of Washington: https://github.com/RosettaCommons/rosetta/blob/main/LICENSE.md and https://rosettacommons.org/software/licensing-faq/

> ⚠️ Note: BindCraft2 is under a [source-available license](https://github.com/PacesaLab/BindCraft2/blob/main/LICENSE) that permits free use (including commercial use) but prohibits providing it to third parties as a hosted service (eg a web application, API, SaaS or hosted workflow platform step) without a separate commercial license. By extension this applies to the `--method bc2` workflow in `nf-binder-design` - running it on your own or your organisation's infrastructure is fine, offering it as a hosted service to others is not.

----

> ⚠️ NOTE: Major change in `v0.2.0` - individual workflows have been shifted into `workflows/`, all launched via a single `main.nf` entry point with the `--method` flag. 
>          To modify any existing wrapper scripts, you should be able to simply use `nextflow run Australian-Protein-Design-Initiative/nf-binder-design --method <method>`.
>          and keep other arguments the same. ⚠️

----

## Documentation

----

**Full documentation at:** https://australian-protein-design-initiative.github.io/nf-binder-design/

An [agent skill](.agents/skills/nf-binder-design/SKILL.md) is included for AI-assisted setup, configuration, and execution of the pipeline workflows.

----

## Quickstart

### Setup

Install [Nextflow](https://www.nextflow.io/docs/latest/install.html).

Pull the workflow:

```bash
nextflow pull Australian-Protein-Design-Initiative/nf-binder-design
```

### AI Agent Skill

An agent skill is included at [`.agents/skills/nf-binder-design/`](.agents/skills/nf-binder-design/SKILL.md) to help AI coding agents set up, configure, and run the pipeline.

The simplest way to use it is to ask your agent directly:

> Install the skill and associated reference docs from
> https://github.com/Australian-Protein-Design-Initiative/nf-binder-design/blob/main/.agents/skills/nf-binder-design/SKILL.md
> and help me get started making protein designs

As an alternative, install it into the current project with [skills](https://github.com/vercel-labs/skills):

```bash
npx skills add Australian-Protein-Design-Initiative/nf-binder-design --skill nf-binder-design
```

### Running on a local GPU workstation

A minimal RFdiffusion binder design run against the PD-L1 example target (requires a local GPU and [Apptainer](https://apptainer.org/)):

```bash
# Make a working directory and download a target PDB
mkdir -p pdl1-rfd/input
cd pdl1-rfd
wget -O input/PDL1.pdb https://raw.githubusercontent.com/Australian-Protein-Design-Initiative/nf-binder-design/refs/heads/main/examples/pdl1-rfd/input/PDL1.pdb

# Run the workflow
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method rfd \
  --input_pdb 'input/*.pdb' \
  --contigs "[A18-132/0 65-120]" \
  --hotspot_res "A56" \
  --rfd_n_designs=4 \
  -profile local \
  -resume
```

### Running on an HPC cluster

```bash
mkdir -p pdl1-rfd/input
cd pdl1-rfd
wget -O input/PDL1.pdb https://raw.githubusercontent.com/Australian-Protein-Design-Initiative/nf-binder-design/refs/heads/main/examples/pdl1-rfd/input/PDL1.pdb

nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method rfd \
  --input_pdb 'input/*.pdb' \
  --contigs "[A18-132/0 65-120]" \
  --hotspot_res "A56" \
  --rfd_n_designs=4 \
  -profile slurm \
  -resume
```

> You'll almost certainly need to create a custom configuration file for your HPC cluster. See `conf/platforms/` for specific HPC platform configuration examples, eg `-profile slurm,m3`.

### Commandline options

For any workflow, list available options with `--help`:

```bash
nextflow run Australian-Protein-Design-Initiative/nf-binder-design \
  --method rfd --help
```

Available methods: `rfd`, `rfd3`, `rfd4_proteina`, `rfd_partial`, `bindcraft`, `bc2`, `germinal`, `boltzgen`, `fold`, `fold_pulldown`, `foldseek`, `inverse_fold`

Any `--params` option can alternatively be defined in a `params.json` file and passed with `-params-file params.json`.

For running tests and other contributor notes, see [Development](https://australian-protein-design-initiative.github.io/nf-binder-design/extra/development/).

## More examples

See the [examples](examples/) directory and [workflow documentation](https://australian-protein-design-initiative.github.io/nf-binder-design/) for other methods (including Germinal), HPC configs, and production-scale runs.

## License

MIT

> Note that some software dependencies of the pipeline are under less permissive licenses - in particular, RFdiffusion and BindCraft use [Rosetta/PyRosetta](https://github.com/RosettaCommons/rosetta/blob/main/LICENSE.md) which is **only free for Non-Commercial use**.
>
> BindCraft2 uses a [hosting-restricted license](https://github.com/PacesaLab/BindCraft2/blob/main/LICENSE): the `--method bc2` workflow may not be provided to third parties as a hosted service without a commercial license from the BindCraft2 copyright holders.
