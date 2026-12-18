#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# ///

"""
Generic Protenix (AF3-style) input JSON for the standalone fold.nf
PROTENIX_FOLD subworkflow.

Builds one {"proteinChain": {"sequence": ..., "count": 1}} entry per input
FASTA record, wrapped in the top-level {"name": ..., "sequences": [...]}
list-of-jobs format `protenix pred -i` expects (ground truth confirmed by
inspecting protenix:v2.0.0-weights' protenix/data/inference/json_parser.py
and runner/inference.py on 2026-07-17: `sequences` entries are keyed by
entity type - "proteinChain"/"dnaSequence"/"rnaSequence"/"ligand"/"ion" - and
the top-level "name" field becomes the output sample_name/directory).

Precomputed MSA (monomer contract, confirmed against
runner/msa_search.py's need_msa_search() and
protenix/data/msa/msa_featurizer.py on 2026-07-17): a per-chain a3m is fed via
the proteinChain entry's "unpairedMsaPath" field (a plain a3m file path,
query sequence first) - this is the *current* field name; the older
`{"msa": {"precomputed_msa_dir": ...}}` form (with `pairing.a3m`/
`non_pairing.a3m` inside) still works but only logs a deprecation warning, so
we always emit the new field. If present and the path exists, Protenix skips
its own MSA search entirely (need_msa_search() returns False), matching how
boltz/rf3 consume our shared a3m via `msa:`/`msa_path`.

Multimer: pass one --a3m (unpairedMsaPath) per chain in record order, and one
--paired-a3m (pairedMsaPath) per chain. Protenix pairs chains internally by
species *mnemonic* (_HUMAN, _9BETA via MSAPairingEngine.get_species_ids), NOT
numeric TaxID=, so the paired a3m headers must carry the mnemonic
(bin/fold/msa_taxonomy.py --tool protenix renders both files). A single --a3m with a
single-record FASTA is the monomer case (unpaired only; single chains don't
pair).

Templates: with --templates-dir (bin/fold/match_templates.py output), each chain
listed in --template-chains (default: all) gets a templatesPath JSON of matched
templates ({mmcif, queryIndices, templateIndices}, the format AF3 uses), written
under TEMPLATE_DIR_NAME. JSON templates need a Protenix build that includes
upstream commit c5b7446, and `protenix pred --use_template true`.
"""

import argparse
import json
import logging
import sys
from pathlib import Path
from typing import List, Optional, Sequence

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from fold_spec import build_overlay, parse_chain_list
from make_af3_input import CHAIN_IDS, chain_templates

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
log = logging.getLogger(__name__)


def parse_fasta_records(fasta_path: Path) -> List[str]:
    """Return one sequence string per FASTA record, in file order (no external deps)."""
    records: List[str] = []
    current: List[str] = []
    for line in fasta_path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current:
                records.append("".join(current))
                current = []
        else:
            current.append(line)
    if current:
        records.append("".join(current))
    return records


def a3m_query(a3m_path: Path) -> Optional[str]:
    """First sequence in an a3m (skipping ColabFold '#' lines), gaps removed."""
    seq: List[str] = []
    seen_header = False
    for raw in a3m_path.read_text().replace("\x00", "").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith(">"):
            if seen_header:
                break
            seen_header = True
        elif seen_header:
            seq.append(line)
    return "".join(seq).replace("-", "").upper() if seen_header else None


def _check_query(path: Path, seq: str, chain_index: int) -> None:
    # A mis-ordered bundle otherwise folds each chain with another chain's MSA
    # without any error from Protenix.
    query = a3m_query(path)
    if query is not None and query != seq.upper():
        raise ValueError(
            f"chain {chain_index}: first sequence in {path.name} does not match the FASTA "
            f"record - MSA files are not in chain order"
        )


def _match_per_chain(paths: Optional[List[Path]], n_seq: int, flag: str) -> Optional[List[Path]]:
    if not paths:
        return None
    if len(paths) != n_seq:
        raise ValueError(
            f"{flag} got {len(paths)} file(s) for {n_seq} chain(s); "
            f"pass exactly one per chain in record order"
        )
    return paths


TEMPLATE_DIR_NAME = "protenix_templates"


def _ccd_prefix(code: str) -> str:
    return code if code.startswith("CCD_") else f"CCD_{code}"


def make_protenix_input(
    fasta_path: Path,
    name: str,
    unpaired_a3m_paths: Optional[List[Path]] = None,
    paired_a3m_paths: Optional[List[Path]] = None,
    out_dir: Path = Path("."),
    templates_dir: Optional[Path] = None,
    template_chains: Optional[List[str]] = None,
    spec_path: Optional[Path] = None,
    on_unsupported: str = "error",
    n_target_chains: Optional[int] = None,
    spec_binder_chains: Optional[Sequence[str]] = None,
) -> dict:
    sequences = parse_fasta_records(fasta_path)
    if not sequences:
        raise ValueError(f"No FASTA records found in {fasta_path}")
    if len(sequences) > len(CHAIN_IDS):
        raise ValueError(f"{len(sequences)} chains exceeds the {len(CHAIN_IDS)} supported")

    overlay = None
    if spec_path is not None and spec_path.exists() and spec_path.stat().st_size > 0:
        overlay = build_overlay(
            json.loads(spec_path.read_text()),
            sequences,
            n_target_chains=n_target_chains,
            spec_binder_chains=spec_binder_chains,
            require_target_match=True,
            on_unsupported=on_unsupported,
        )

    n = len(sequences)
    unpaired = _match_per_chain(unpaired_a3m_paths, n, "--a3m")
    paired = _match_per_chain(paired_a3m_paths, n, "--paired-a3m")

    (out_dir / TEMPLATE_DIR_NAME).mkdir(parents=True, exist_ok=True)
    entries = []
    chain_to_entity_id = {}
    for i, seq in enumerate(sequences):
        protein_chain = {"sequence": seq, "count": 1}
        # Basename so fold.nf can overwrite the staged a3m in-task (MSA
        # subsample) without rewriting this JSON. a3m paths match chains by
        # position (record order); a single file only for a monomer.
        if unpaired:
            _check_query(unpaired[i], seq, i)
            protein_chain["unpairedMsaPath"] = unpaired[i].name
        if paired:
            _check_query(paired[i], seq, i)
            protein_chain["pairedMsaPath"] = paired[i].name
        cid = CHAIN_IDS[i]
        chain_to_entity_id[cid] = len(entries) + 1
        templates = chain_templates(templates_dir, seq) if (not template_chains or cid in template_chains) else []
        if templates:
            rel = f"{TEMPLATE_DIR_NAME}/chain_{cid}.json"
            (out_dir / rel).write_text(json.dumps(templates))
            protein_chain["templatesPath"] = rel
            log.info("chain %s: %d template(s)", cid, len(templates))
        if overlay is not None and cid in overlay.modifications:
            protein_chain["modifications"] = [
                {"ptmType": _ccd_prefix(code), "ptmPosition": pos}
                for pos, code in overlay.modifications[cid]
            ]
        entries.append({"proteinChain": protein_chain})

    smiles_chains = set()
    if overlay is not None:
        for ent in overlay.entities:
            if ent.kind == "ligand":
                if ent.ccd_codes:
                    lig_val = "CCD_" + "_".join(ent.ccd_codes)
                elif ent.smiles:
                    lig_val = ent.smiles
                    smiles_chains.add(ent.chain_id)
                else:
                    msg = f"Protenix cannot represent ligand chain {ent.chain_id}: neither ccdCodes nor smiles specified"
                    if on_unsupported == "error":
                        raise ValueError(
                            msg + ". Pass --drop_unsupported_entities (or --refold_drop_unsupported_entities) to omit it."
                        )
                    log.warning("%s (dropping ligand)", msg)
                    continue
                chain_to_entity_id[ent.chain_id] = len(entries) + 1
                entries.append({"ligand": {"ligand": lig_val, "count": 1}})
            elif ent.kind in ("dna", "rna"):
                chain_to_entity_id[ent.chain_id] = len(entries) + 1
                key = "dnaSequence" if ent.kind == "dna" else "rnaSequence"
                nuc = {"sequence": ent.sequence, "count": 1}
                if ent.modifications:
                    nuc["modifications"] = [
                        {"modificationType": _ccd_prefix(code), "basePosition": pos}
                        for pos, code in ent.modifications
                    ]
                entries.append({key: nuc})

    result = {"name": name, "sequences": entries}
    if overlay is not None and overlay.bonds:
        covalent_bonds = []
        for b in overlay.bonds:
            if b.chain_id1 in smiles_chains or b.chain_id2 in smiles_chains:
                msg = (
                    f"Protenix cannot represent covalent bond {b.chain_id1}-{b.chain_id2}: "
                    "covalent bonds require CCD atom names, not SMILES ligands"
                )
                if on_unsupported == "error":
                    raise ValueError(
                        msg + ". Pass --drop_unsupported_entities (or --refold_drop_unsupported_entities) to omit the bond."
                    )
                log.warning("%s (dropping bond)", msg)
                continue
            if b.chain_id1 not in chain_to_entity_id or b.chain_id2 not in chain_to_entity_id:
                msg = f"Protenix cannot represent covalent bond {b.chain_id1}-{b.chain_id2}: endpoint entity was dropped"
                if on_unsupported == "error":
                    raise ValueError(
                        msg + ". Pass --drop_unsupported_entities (or --refold_drop_unsupported_entities) to omit the bond."
                    )
                log.warning("%s (dropping bond)", msg)
                continue
            covalent_bonds.append({
                "entity1": str(chain_to_entity_id[b.chain_id1]),
                "copy1": 1,
                "position1": str(b.res1),
                "atom1": b.atom1,
                "entity2": str(chain_to_entity_id[b.chain_id2]),
                "copy2": 1,
                "position2": str(b.res2),
                "atom2": b.atom2,
            })
        if covalent_bonds:
            result["covalent_bonds"] = covalent_bonds
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--fasta", required=True, help="FASTA file (one record per chain)")
    parser.add_argument("--name", required=True, help="Protenix 'name' field (also the output sample_name)")
    parser.add_argument(
        "--a3m",
        nargs="+",
        default=None,
        help="Optional unpairedMsaPath a3m(s): one per chain in record order (or single for a monomer)",
    )
    parser.add_argument(
        "--paired-a3m",
        dest="paired_a3m",
        nargs="+",
        default=None,
        help="Optional pairedMsaPath a3m(s) for multimer: one per chain in record order",
    )
    parser.add_argument("--templates-dir", dest="templates_dir", default=None, help="Matched-templates directory (bin/fold/match_templates.py)")
    parser.add_argument("--template-chains", dest="template_chains", nargs="+", default=None, help="Chain ID(s) that may be templated (default: all)")
    parser.add_argument("--spec", default=None, help="Optional AF3 folding-spec JSON to overlay non-polymer entities and bonds")
    parser.add_argument(
        "--on-unsupported",
        dest="on_unsupported",
        choices=("error", "drop"),
        default="error",
        help="How to handle entities or bonds unsupported by Protenix [default: error]",
    )
    parser.add_argument("--n-target-chains", dest="n_target_chains", type=int, default=None,
                        help="Number of leading target protein chains in --fasta when disambiguating spec chain roles")
    parser.add_argument("--spec-binder-chains", dest="spec_binder_chains", default=None,
                        help="Comma-separated binder chain ID(s) in --spec (empty string for target-only specs)")
    parser.add_argument("-o", "--output", required=True, help="Output JSON path")
    args = parser.parse_args()

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    spec = make_protenix_input(
        fasta_path=Path(args.fasta),
        name=args.name,
        unpaired_a3m_paths=[Path(p) for p in args.a3m] if args.a3m else None,
        paired_a3m_paths=[Path(p) for p in args.paired_a3m] if args.paired_a3m else None,
        out_dir=out_path.parent,
        templates_dir=Path(args.templates_dir) if args.templates_dir else None,
        template_chains=args.template_chains,
        spec_path=Path(args.spec) if args.spec else None,
        on_unsupported=args.on_unsupported,
        n_target_chains=args.n_target_chains,
        spec_binder_chains=parse_chain_list(args.spec_binder_chains),
    )
    # protenix pred's `-i` input is a JSON list of jobs, even for a single job
    # (see runner/inference.py's infer_predict: `if not isinstance(json_data, list)...`).
    with open(out_path, "w") as f:
        json.dump([spec], f, indent=2)
    log.info("Wrote Protenix input JSON (1 job, %d chain(s)) to %s", len(spec["sequences"]), out_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
