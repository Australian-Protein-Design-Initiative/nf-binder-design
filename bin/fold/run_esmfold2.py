#!/usr/bin/env python
# /// script
# requires-python = ">=3.12"
# ///

"""
ESMFold2 structure prediction driver for fold.nf's ESMFOLD2_FOLD.

The `esm` package (3.5.1) ships NO command-line entry point - no
`[project.scripts]`, no `__main__.py` - so unlike every other fold.nf engine this
one is driven by our own script around the documented Python API:

    model = EsmFold2Model.from_pretrained("biohub/ESMFold2.1", device="cuda").eval()
    result = ESMFold2InputBuilder().fold(model, spi, num_diffusion_samples=N, seed=S)

Conventions this script has to honour (esm 3.5.1; the fold API is unchanged
from 3.4.1.post1):
  - MULTIMER PAIRING IS DONE BY THE LIBRARY. We pass one a3m per chain and it
    builds the paired + block-diagonal layout itself, reading `key=<taxid>` from
    each hit header (models/esmfold2/paired_msa.py). Render those headers with
    `bin/fold/msa_taxonomy.py --tool esmfold2`; rows with no `key=` stay in the
    file as that chain's unpaired tail.
  - `fold()` returns a bare MolecularComplexResult for num_diffusion_samples=1
    and a LIST otherwise, so the result is always normalised to a list here.
  - result.plddt is per token on a 0-1 scale (not 0-100), result.pae is a token
    x token matrix in Angstroms, and result.pde / .num_tokens are never
    populated by decode().
  - The `-Fast` checkpoint has no MSA encoder and silently IGNORES MSAs, so MSA
    runs need the full `biohub/ESMFold2.1` (see --model).

--seed takes a list, and each seed is folded in turn with the model already
resident. Several seeds in one invocation is how a run gets independent replicates
cheaply: five seeds re-run the whole prediction, where --num-diffusion-samples 5
varies only the diffusion noise over one trunk pass, and loading the checkpoint
once rather than five times is most of the saving on a small complex.

Outputs per seed and diffusion sample, named so the shared FOLD_PARSE_CONFIDENCE /
ipsae.py path can consume them unchanged:

    <name>_seed_<S>_sample_<i>_model.cif
    <name>_seed_<S>_sample_<i>_confidences.json          (atom_plddts, pae)
    <name>_seed_<S>_sample_<i>_summary_confidences.json  (ptm, iptm, chain_pair_iptm)

Those two JSONs deliberately use AlphaFold3's key names and shapes: ipsae.py's
af3 branch reads `atom_plddts` indexed by mmCIF atom serial plus a sibling
*_summary_confidences.json with a chain-ordered `chain_pair_iptm` matrix, so
emitting that shape needs no new ipsae format. `atom_plddts` is read back out of
the mmCIF B-factor column we just wrote (to_mmcif() puts pLDDT there), which
guarantees it is indexed exactly like the atoms ipsae.py parses from that same
file rather than relying on an assumed token-to-atom expansion.

ESMFold2 reports no ranking score, so that column is left blank downstream -
rank on iptm / plddt / ipsae instead.
"""

import argparse
import json
import logging
import string
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from fold_spec import Overlay, build_overlay, parse_chain_list
from make_af3_input import _match_per_chain, parse_fasta_records, read_a3m_records

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
log = logging.getLogger(__name__)

CHAIN_IDS = string.ascii_uppercase


@dataclass
class ChainSpec:
    """One protein chain: its ESMFold2 chain id, sequence and optional a3m."""

    chain_id: str
    sequence: str
    a3m: Optional[Path] = None


def build_chain_specs(
    fasta_path: Path,
    a3m_paths: Optional[List[Path]] = None,
    single_sequence: bool = False,
) -> List[ChainSpec]:
    """Pair FASTA records with per-chain a3ms, in record order.

    The a3m's first row must be the chain's own query sequence - ESMFold2 treats
    row 0 as the query, so a mismatch silently folds the wrong alignment.
    """
    sequences = parse_fasta_records(fasta_path)
    if not sequences:
        raise ValueError(f"No FASTA records found in {fasta_path}")
    if len(sequences) > len(CHAIN_IDS):
        raise ValueError(f"{len(sequences)} chains exceeds the {len(CHAIN_IDS)} supported")

    per_chain = [None] * len(sequences) if single_sequence \
        else _match_per_chain(a3m_paths, len(sequences), "--a3m")

    specs: List[ChainSpec] = []
    for i, seq in enumerate(sequences):
        cid = CHAIN_IDS[i]
        a3m = per_chain[i]
        if a3m is not None:
            records = read_a3m_records(Path(a3m).read_text())
            if not records:
                log.warning("chain %s: %s has no records - folding it single-sequence", cid, Path(a3m).name)
                a3m = None
            else:
                first = records[0][1].replace("-", "")
                if first.upper() != seq.upper():
                    raise ValueError(
                        f"chain {cid}: first sequence in {Path(a3m).name} does not match the "
                        f"FASTA sequence (the query must be the first MSA row)"
                    )
        specs.append(ChainSpec(chain_id=cid, sequence=seq, a3m=Path(a3m) if a3m is not None else None))
    return specs


def tokenised_residues(spi, bonds=()) -> Dict[str, List[List[str]]]:
    """{chain_id: [[atom names], ...]} - the input as ESMFold2 tokenises it.

    The atom list of a residue is not the CCD's: a standard protein residue uses
    `PROTEIN_HEAVY_ATOMS`, a modified one uses the CCD minus its leaving atoms, and
    a CCD ligand residue drops its leaving atoms whenever its chain carries any
    bond. Rather than reimplement those rules, tokenise the input and read them back.
    `bonds` only has to name the right chains - the chain ids are all
    `build_chains_from_input` reads the bond list for - so placeholder indices do.
    """
    from esm.models.esmfold2.prepare_input import build_chains_from_input
    from esm.utils.structure.input_builder import CovalentBond, StructurePredictionInput

    probe = StructurePredictionInput(
        sequences=spi.sequences,
        covalent_bonds=[
            CovalentBond(b.chain_id1, 0, 0, b.chain_id2, 0, 0) for b in bonds
        ],
    )
    chains, tokens, atoms = build_chains_from_input(probe)
    chain_by_asym = {c.asym_id: c.chain_id for c in chains}
    by_residue: Dict[tuple, List[str]] = {}
    for atom in atoms:
        if not atom.is_valid or atom.token_index >= len(tokens):
            continue
        token = tokens[atom.token_index]
        by_residue.setdefault((token.asym_id, token.residue_index), []).append(atom.name)

    by_chain: Dict[str, Dict[int, List[str]]] = {c.chain_id: {} for c in chains}
    for (asym_id, res_idx), names in by_residue.items():
        by_chain[chain_by_asym[asym_id]][int(res_idx)] = names

    out: Dict[str, List[List[str]]] = {}
    for cid, res_map in by_chain.items():
        if not res_map:
            out[cid] = []
        else:
            max_idx = max(res_map)
            out[cid] = [res_map.get(i, []) for i in range(max_idx + 1)]
    return out


def resolve_covalent_bonds(spi, bonds):
    """Overlay bonds, which name an atom, as ESMFold2 `CovalentBond`s, which index one.

    `CovalentBond` takes 0-based indices into the residue's tokenised atom list, so
    the name is looked up in the list `tokenised_residues` read back.
    """
    from esm.utils.structure.input_builder import CovalentBond

    residues = tokenised_residues(spi, bonds)

    def atom_index(chain_id: str, position: int, atom_name: str) -> int:
        if chain_id not in residues:
            raise ValueError(f"bond names chain {chain_id}, which this input has no chain for")
        chain = residues[chain_id]
        names = chain[position - 1] if 1 <= position <= len(chain) else None
        if not names:
            raise ValueError(
                f"bond names residue {position} of chain {chain_id}, which does not exist"
            )
        if atom_name not in names:
            raise ValueError(
                f"bond names atom {atom_name} in residue {position} of chain {chain_id}, "
                f"which has {', '.join(names)}. Either the position names a different "
                f"residue from the one the bond meant, or the atom is a leaving atom, "
                f"which a bonded residue does not keep."
            )
        return names.index(atom_name)

    resolved = []
    for b in bonds:
        resolved.append(
            CovalentBond(
                chain_id1=b.chain_id1,
                res_idx1=b.res1 - 1,
                atom_idx1=atom_index(b.chain_id1, b.res1, b.atom1),
                chain_id2=b.chain_id2,
                res_idx2=b.res2 - 1,
                atom_idx2=atom_index(b.chain_id2, b.res2, b.atom2),
            )
        )
        log.info(
            "bond %s:%d:%s - %s:%d:%s",
            b.chain_id1, b.res1, b.atom1, b.chain_id2, b.res2, b.atom2,
        )
    return resolved



def relabel_ligand_residues(cif_text: str, plan: Dict[str, List[Tuple[str, int]]]) -> str:
    """Give each residue of a multi-CCD ligand chain its own code and number.

    ESMFold2's `to_mmcif()` writes the first residue's component code and sequence
    number for every atom of a ligand chain, so a NAG-NAG-BMA glycan comes out as 39
    atoms of "NAG 1". The atoms and their order are right - only the labels are not -
    so this walks each chain's atoms in order and relabels them from `plan`, which is
    `{chain_id: [(ccd_code, atom_count), ...]}`.

    Without it the published structure misstates its own chemistry: anything that
    reads the file back (PyRosetta, PXMeter, a viewer) is told the mannose is a NAG.
    """
    if not plan:
        return cif_text

    lines = cif_text.splitlines(keepends=True)
    tags: List[str] = []
    start = None
    for i, line in enumerate(lines):
        if line.strip().startswith("_atom_site."):
            if start is None:
                start = i
            tags.append(line.strip().split(".", 1)[1].split()[0])
    if start is None:
        return cif_text
    needed = ("label_asym_id", "label_comp_id", "auth_comp_id", "label_seq_id", "auth_seq_id")
    if any(t not in tags for t in needed):
        log.warning("mmCIF _atom_site loop is missing %s - leaving ligand labels alone",
                    ", ".join(t for t in needed if t not in tags))
        return cif_text
    cols = {t: tags.index(t) for t in needed}

    # Flatten each chain's plan to one (code, number) per atom, in order.
    per_atom = {
        chain_id: [(code, n + 1) for n, (code, count) in enumerate(residues) for _ in range(count)]
        for chain_id, residues in plan.items()
    }
    seen = {chain_id: 0 for chain_id in plan}

    out = []
    in_atom_site_rows = False
    atom_site_end_idx = start + len(tags)
    for i, line in enumerate(lines):
        stripped = line.strip()
        if i == atom_site_end_idx:
            in_atom_site_rows = True
        if in_atom_site_rows and (
            not stripped
            or stripped.startswith("#")
            or stripped.startswith("loop_")
            or stripped.startswith("_")
            or stripped.startswith("data_")
        ):
            in_atom_site_rows = False
        if not in_atom_site_rows:
            out.append(line)
            continue
        fields = line.split()
        if len(fields) <= max(cols.values()) or fields[cols["label_asym_id"]] not in per_atom:
            out.append(line)
            continue
        chain_id = fields[cols["label_asym_id"]]
        index = seen[chain_id]
        if index >= len(per_atom[chain_id]):
            log.warning(
                "chain %s has more atoms than the %d the spec accounts for - leaving the "
                "rest labelled as written", chain_id, len(per_atom[chain_id])
            )
            out.append(line)
            continue
        code, number = per_atom[chain_id][index]
        seen[chain_id] = index + 1
        for tag in ("label_comp_id", "auth_comp_id"):
            fields[cols[tag]] = code
        for tag in ("label_seq_id", "auth_seq_id"):
            fields[cols[tag]] = str(number)
        out.append(" ".join(fields) + "\n")
    return "".join(out)


def atom_plddts_from_cif(cif_text: str) -> List[float]:
    """Per-atom B-factors from an mmCIF, indexed by (atom serial - lowest serial).

    to_mmcif() writes pLDDT into the B-factor column, and ipsae.py indexes its
    atom_plddts array by `_atom_site.id` minus the lowest serial in the file, so
    reading the same file back reproduces exactly that indexing.
    """
    tags: List[str] = []
    rows: List[List[str]] = []
    in_loop = False
    for line in cif_text.splitlines():
        s = line.strip()
        if s.startswith("_atom_site."):
            tags.append(s.split(".", 1)[1].split()[0])
            in_loop = True
            continue
        if in_loop:
            if not s or s.startswith("#") or s.startswith("_") or s == "loop_":
                break
            rows.append(s.split())

    if not tags or not rows:
        raise ValueError("mmCIF has no _atom_site loop to read B-factors from")
    for required in ("id", "B_iso_or_equiv"):
        if required not in tags:
            raise ValueError(f"mmCIF _atom_site loop has no {required} column")
    i_id = tags.index("id")
    i_b = tags.index("B_iso_or_equiv")

    serials: List[int] = []
    values: List[float] = []
    for row in rows:
        if len(row) <= max(i_id, i_b):
            continue
        try:
            serials.append(int(row[i_id]))
            values.append(float(row[i_b]))
        except ValueError:
            continue
    if not serials:
        raise ValueError("mmCIF _atom_site loop has no parseable atom rows")

    base = min(serials)
    plddts = [0.0] * (max(serials) - base + 1)
    for serial, value in zip(serials, values):
        plddts[serial - base] = value
    return plddts


def chain_pair_iptm_matrix(pair_chains_iptm, n_chains: int) -> Optional[List[List[float]]]:
    """ESMFold2's [n_chains, n_chains] ipTM as a plain nested list, or None.

    ipsae.py's af3 branch indexes this by chain letter position (A->0, B->1),
    which is the order build_chain_specs assigns, so no remapping is needed.
    """
    if pair_chains_iptm is None:
        return None
    matrix = [[float(v) for v in row] for row in pair_chains_iptm.tolist()]
    if len(matrix) != n_chains:
        log.warning(
            "pair_chains_iptm is %dx%d for %d chains - writing it through unchanged",
            len(matrix), len(matrix[0]) if matrix else 0, n_chains,
        )
    return matrix


def sample_outputs(
    result, chain_ids: Sequence[str], seed: int, sample: int,
    ligand_plan: Optional[Dict[str, List[Tuple[str, int]]]] = None,
) -> Dict[str, object]:
    """Build the mmCIF text plus the two confidence JSONs for one sample.

    `chain_ids` is every chain folded, not just the FASTA's: a spec overlay adds
    glycan and nucleic acid chains after them, and both the chain_ids list and the
    chain_pair_iptm matrix are indexed over the whole complex.
    """
    cif_text = relabel_ligand_residues(result.complex.to_mmcif(), ligand_plan or {})
    plddt = result.plddt
    mean_plddt = float(plddt.mean()) if plddt is not None else None

    confidences: Dict[str, object] = {"atom_plddts": atom_plddts_from_cif(cif_text)}
    if result.pae is not None:
        confidences["pae"] = result.pae.tolist()
    if plddt is not None:
        # Named token_plddts, not plddt: ipsae.py's normalize_token_pae_json()
        # aliases a bare "plddt" key onto atom_plddts, which this is not.
        confidences["token_plddts"] = [float(v) for v in plddt.tolist()]

    summary: Dict[str, object] = {
        "ptm": None if result.ptm is None else float(result.ptm),
        "iptm": None if result.iptm is None else float(result.iptm),
        "plddt": mean_plddt,
        "chain_ids": list(chain_ids),
        "seed": seed,
        "sample": sample,
    }
    matrix = chain_pair_iptm_matrix(result.pair_chains_iptm, len(chain_ids))
    if matrix is not None:
        summary["chain_pair_iptm"] = matrix
    return {"cif": cif_text, "confidences": confidences, "summary": summary}


def write_sample(out_dir: Path, name: str, seed: int, sample: int, outputs: Dict[str, object]) -> str:
    prefix = f"{name}_seed_{seed}_sample_{sample}"
    (out_dir / f"{prefix}_model.cif").write_text(outputs["cif"])
    (out_dir / f"{prefix}_confidences.json").write_text(json.dumps(outputs["confidences"]))
    (out_dir / f"{prefix}_summary_confidences.json").write_text(json.dumps(outputs["summary"], indent=2))
    return prefix


def main() -> int:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--fasta", required=True, type=Path, help="Input FASTA; one record per chain.")
    p.add_argument("--name", required=True, help="Output file prefix (fold.nf meta.id).")
    p.add_argument("--output-dir", type=Path, default=Path("output"), help="Directory for the outputs.")
    p.add_argument(
        "--a3m", type=Path, nargs="*",
        help="One a3m per FASTA record, in record order. Multimer a3ms should carry "
             "key=<taxid> headers (msa_taxonomy.py --tool esmfold2).",
    )
    p.add_argument(
        "--single-sequence", action="store_true",
        help="Ignore --a3m and fold from sequence alone (ESMFold2's single-sequence mode).",
    )
    p.add_argument(
        "--spec", type=Path,
        help="AlphaFold3 input JSON (REFOLD_SPEC's refold_spec.json) whose non-polymer "
             "entities, modifications and covalent bonds are folded alongside the FASTA's "
             "chains. Chains are matched by sequence; see bin/fold/fold_spec.py.",
    )
    p.add_argument(
        "--on-unsupported",
        dest="on_unsupported",
        choices=("error", "drop"),
        default="error",
        help="How to handle entities or bonds unsupported by ESMFold2 [default: error]",
    )
    p.add_argument(
        "--n-target-chains",
        dest="n_target_chains",
        type=int,
        default=None,
        help="Number of leading target protein chains in --fasta when disambiguating spec chain roles.",
    )
    p.add_argument(
        "--spec-binder-chains",
        dest="spec_binder_chains",
        default=None,
        help="Comma-separated binder chain ID(s) in --spec (empty string for target-only specs).",
    )
    p.add_argument("--model", default="biohub/ESMFold2.1", help="HuggingFace repo id or local snapshot dir.")
    p.add_argument(
        "--seed", default="42",
        help="Seed, or a comma-separated list of them. Each is folded in turn with the "
             "model loaded once, and names its own output files [default: 42]",
    )
    p.add_argument("--num-diffusion-samples", type=int, default=1)
    p.add_argument("--num-loops", type=int, help="esm default: 20")
    p.add_argument("--num-sampling-steps", type=int, help="esm default: 200")
    p.add_argument("--msa-max-depth", type=int, help="Rows kept per loop; esm default: 1024")
    p.add_argument(
        "--kernel-backend", default="fused", choices=["fused", "fast", "none"],
        help="model.set_kernel_backend(); fused is bit-exact Triton, fast adds approximate kernels, none is the reference path.",
    )
    p.add_argument("--esmc-precision", default="bf16", choices=["bf16", "fp32", "fp8"])
    p.add_argument("--chunk-size", type=int, help="model.set_chunk_size(); esm default 64, 0 disables chunking.")
    p.add_argument("--ccd-cache", type=Path, help="Directory holding ccd.pkl (else it is fetched from HuggingFace).")
    p.add_argument("--local-files-only", action="store_true", help="Never reach HuggingFace for weights.")
    p.add_argument("--device", default="cuda")
    args = p.parse_args()

    try:
        seeds = [int(s.strip()) for s in str(args.seed).split(",") if s.strip()]
    except ValueError:
        p.error(f"--seed takes integers, got '{args.seed}'")
    if not seeds:
        p.error("--seed needs at least one value")

    specs = build_chain_specs(args.fasta, args.a3m, args.single_sequence)
    overlay = (
        build_overlay(
            json.loads(args.spec.read_text()),
            [s.sequence for s in specs],
            n_target_chains=args.n_target_chains,
            spec_binder_chains=parse_chain_list(args.spec_binder_chains),
            require_target_match=True,
            on_unsupported=args.on_unsupported,
        )
        if args.spec is not None and args.spec.exists() and args.spec.stat().st_size > 0
        else Overlay()
    )
    n_with_msa = sum(1 for s in specs if s.a3m is not None)
    log.info(
        "ESMFold2 %s: %d chain(s), %d with an MSA, %d diffusion sample(s), seed(s) %s",
        args.name, len(specs), n_with_msa, args.num_diffusion_samples,
        ",".join(str(s) for s in seeds),
    )
    if overlay:
        log.info(
            "spec %s: %d carried entity(ies) (%s), %d bond(s), %d modified residue(s)",
            args.spec.name,
            len(overlay.entities),
            ", ".join(f"{e.chain_id}:{e.kind}" for e in overlay.entities) or "none",
            len(overlay.bonds),
            sum(len(m) for m in overlay.modifications.values()),
        )
    if n_with_msa and "fast" in str(args.model).lower():
        log.warning(
            "--model %s looks like the -Fast checkpoint, which has no MSA encoder and "
            "IGNORES MSAs silently. Use biohub/ESMFold2.1 for MSA runs.", args.model
        )

    import torch
    from esm.models.esmfold2 import (
        DNAInput,
        ESMFold2InputBuilder,
        EsmFold2Model,
        LigandInput,
        ProteinInput,
        RNAInput,
        StructurePredictionInput,
    )
    from esm.utils.msa import MSA
    from esm.utils.structure.input_builder import Modification

    model = EsmFold2Model.from_pretrained(
        args.model,
        device=args.device,
        esmc_precision=args.esmc_precision,
        local_files_only=args.local_files_only,
    ).eval()
    model.set_kernel_backend(None if args.kernel_backend == "none" else args.kernel_backend)
    if args.chunk_size is not None:
        model.set_chunk_size(None if args.chunk_size == 0 else args.chunk_size)

    builder = ESMFold2InputBuilder(ccd_cache=args.ccd_cache)
    sequences = [
        ProteinInput(
            id=s.chain_id,
            sequence=s.sequence,
            msa=MSA.from_a3m(str(s.a3m)) if s.a3m is not None else None,
            modifications=[
                Modification(position=pos - 1, ccd=ccd)
                for pos, ccd in overlay.modifications.get(s.chain_id, [])
            ] or None,
        )
        for s in specs
    ]
    # Everything the FASTA could not carry takes the chain ids after the FASTA's,
    # which is the lettering build_overlay already put its bonds in: the non-polymer
    # entities, and the nucleic acid chains, which are polymers but not protein ones.
    nucleic = {"dna": DNAInput, "rna": RNAInput}
    for e in overlay.entities:
        if e.kind == "ligand":
            sequences.append(LigandInput(id=e.chain_id, ccd=e.ccd_codes, smiles=e.smiles))
            continue
        sequences.append(
            nucleic[e.kind](
                id=e.chain_id,
                sequence=e.sequence,
                modifications=[
                    Modification(position=pos - 1, ccd=ccd)
                    for pos, ccd in (e.modifications or [])
                ] or None,
            )
        )
    folded_chain_ids = [s.chain_id for s in specs] + [e.chain_id for e in overlay.entities]
    spi = StructurePredictionInput(sequences=sequences)
    if overlay.bonds:
        spi.covalent_bonds = resolve_covalent_bonds(spi, overlay.bonds)

    # Only the multi-residue ligand chains: those are the ones to_mmcif() writes as a
    # single residue. A one-residue ligand needs no relabelling, and a polymer chain
    # is already written per residue.
    multi_ccd = [e.chain_id for e in overlay.entities if e.kind == "ligand" and len(e.ccd_codes or []) > 1]
    ligand_plan: Dict[str, List[Tuple[str, int]]] = {}
    if multi_ccd:
        residues = tokenised_residues(spi, overlay.bonds)
        codes = {e.chain_id: list(e.ccd_codes or []) for e in overlay.entities}
        for chain_id in multi_ccd:
            ligand_plan[chain_id] = [
                (code, len(names)) for code, names in zip(codes[chain_id], residues[chain_id])
            ]

    fold_kwargs = {"num_diffusion_samples": args.num_diffusion_samples}
    for key, value in (
        ("num_loops", args.num_loops),
        ("num_sampling_steps", args.num_sampling_steps),
        ("msa_max_depth", args.msa_max_depth),
    ):
        if value is not None:
            fold_kwargs[key] = value

    args.output_dir.mkdir(parents=True, exist_ok=True)
    # One fold() call per seed, with the model already resident. The input is built
    # once as well: nothing in spi depends on the seed.
    for seed in seeds:
        with torch.inference_mode():
            results = builder.fold(model, spi, seed=seed, **fold_kwargs)
        if not isinstance(results, list):
            results = [results]

        for i, result in enumerate(results):
            prefix = write_sample(
                args.output_dir, args.name, seed, i,
                sample_outputs(result, folded_chain_ids, seed, i, ligand_plan),
            )
            log.info(
                "%s: pLDDT %.3f pTM %s ipTM %s",
                prefix,
                float(result.plddt.mean()) if result.plddt is not None else float("nan"),
                f"{result.ptm:.3f}" if result.ptm is not None else "n/a",
                f"{result.iptm:.3f}" if result.iptm is not None else "n/a",
            )
    return 0


if __name__ == "__main__":
    sys.exit(main())
