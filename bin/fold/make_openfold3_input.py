#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# ///

"""
OpenFold3 query JSON for fold.nf's OPENFOLD3_FOLD (precomputed-MSA mode).

OpenFold3 is always run with --use-msa-server false, feeding MSAs from the
pipeline's shared MSA stage. Its precomputed-MSA conventions (v0.5.0) drive the
layout written next to the JSON:

  - Each chain's MSAs live in a directory, and the directory name is the chain's
    representative ID. Directories are named by sequence hash, so identical
    chains share one and OpenFold3 treats the complex as a homomer.
  - Files are selected by stem against MSASettings.max_seq_counts. The unpaired
    MSA is colabfold_main.a3m (in the default aln_order). For multimers the
    species-tagged render from `msa_taxonomy.py --tool openfold3` is written as
    uniprot_hits.a3m, which is in the default msas_to_pair but NOT aln_order, so
    OpenFold3 uses it only for online cross-chain pairing.
  - The first a3m row must be the query: ColabFold '#' lines and NULs are dropped
    and row 0 is checked against the chain sequence.

Templates: with --templates-dir (bin/fold/match_templates.py output), each chain
listed in --template-chains (default: all) gets its matched template mmCIFs in
CIF-direct mode (template_cif_paths / template_cif_chain_ids). The files are
copied into TEMPLATE_DIR_NAME next to the JSON; the predict task points
OpenFold3's template structure_directory there, since it looks templates up as
<structure_directory>/<file stem>.cif and would otherwise fetch from RCSB.

Seeds are not part of the query JSON (OpenFold3 takes them from the runner YAML),
so one JSON serves every batch.
"""

import argparse
import hashlib
import json
import logging
import shutil
import string
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from fold_spec import build_overlay, parse_chain_list
from make_af3_input import CHAIN_IDS, _match_per_chain, clean_a3m, parse_fasta_records

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
log = logging.getLogger(__name__)

MAIN_MSA_NAME = "colabfold_main.a3m"
PAIRING_MSA_NAME = "uniprot_hits.a3m"
TEMPLATE_DIR_NAME = "of3_templates"


def sanitised_name(name: str) -> str:
    """Query key, used by OpenFold3 as the output directory and file prefix."""
    allowed = set(string.ascii_letters + string.digits + "_-.")
    return "".join(c for c in name.replace(" ", "_") if c in allowed)


def msa_dir_name(seq: str) -> str:
    return "msa_" + hashlib.sha1(seq.upper().encode()).hexdigest()[:12]


def chain_templates(templates_dir: Optional[Path], seq: str, out_dir: Path) -> List[dict]:
    if templates_dir is None or not (templates_dir / "index.json").exists():
        return []
    index = json.loads((templates_dir / "index.json").read_text())
    hits = index.get(hashlib.md5(seq.upper().encode()).hexdigest(), [])
    dest = out_dir / TEMPLATE_DIR_NAME
    for h in hits:
        if not (dest / h["cif"]).exists():
            shutil.copy(templates_dir / h["cif"], dest / h["cif"])
    return hits


def make_openfold3_input(
    fasta_path: Path,
    name: str,
    out_dir: Path,
    main_a3m_paths: Optional[List[Path]] = None,
    pairing_a3m_paths: Optional[List[Path]] = None,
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

    multi_ccd_ids = set()
    covalent_ligand_ids = set()
    covalent_nuc_bonds = []
    if overlay is not None:
        carried_kinds = {ent.chain_id: ent.kind for ent in overlay.entities}
        for ent in overlay.entities:
            if ent.kind == "ligand" and ent.ccd_codes and len(ent.ccd_codes) > 1:
                multi_ccd_ids.add(ent.chain_id)
        for bond in overlay.bonds:
            k1 = carried_kinds.get(bond.chain_id1)
            k2 = carried_kinds.get(bond.chain_id2)
            if k1 == "ligand":
                covalent_ligand_ids.add(bond.chain_id1)
            if k2 == "ligand":
                covalent_ligand_ids.add(bond.chain_id2)
            if k1 in ("dna", "rna") or k2 in ("dna", "rna"):
                covalent_nuc_bonds.append(bond)
        covalent_poly_bonds = [
            b for b in overlay.bonds
            if carried_kinds.get(b.chain_id1) not in ("ligand", "dna", "rna")
            and carried_kinds.get(b.chain_id2) not in ("ligand", "dna", "rna")
        ]
        if multi_ccd_ids or covalent_ligand_ids or covalent_nuc_bonds or covalent_poly_bonds:
            reasons = []
            if multi_ccd_ids:
                details = [
                    f"{ent.chain_id} ({'+'.join(ent.ccd_codes)})"
                    for ent in overlay.entities
                    if ent.chain_id in multi_ccd_ids
                ]
                reasons.append(f"multi-CCD ligand(s): {', '.join(details)}")
            if covalent_ligand_ids:
                reasons.append(
                    f"covalent ligand bond(s) on chain(s): {', '.join(sorted(covalent_ligand_ids))}"
                )
            if covalent_nuc_bonds:
                reasons.append(f"{len(covalent_nuc_bonds)} nucleic-acid covalent bond(s)")
            if covalent_poly_bonds:
                reasons.append(f"{len(covalent_poly_bonds)} polymer covalent bond(s)")
            msg = (
                "OpenFold3 cannot represent " + "; ".join(reasons)
                + ". Pass --drop_unsupported_entities (or --refold_drop_unsupported_entities) "
                + "to drop them and fold the rest."
            )
            if on_unsupported == "error":
                raise ValueError(msg)
            log.warning("%s (dropping unsupported entities/bonds)", msg)

    n = len(sequences)
    main = _match_per_chain(main_a3m_paths, n, "--a3m")
    pairing = _match_per_chain(pairing_a3m_paths, n, "--pairing-a3m")

    (out_dir / TEMPLATE_DIR_NAME).mkdir(parents=True, exist_ok=True)
    written: Dict[str, int] = {}
    chains = []
    for i, seq in enumerate(sequences):
        cid = CHAIN_IDS[i]
        dname = msa_dir_name(seq)
        if dname not in written:
            d = out_dir / dname
            d.mkdir(parents=True, exist_ok=True)
            (d / MAIN_MSA_NAME).write_text(clean_a3m(main[i], seq, cid))
            if pairing[i] is not None:
                (d / PAIRING_MSA_NAME).write_text(clean_a3m(pairing[i], seq, cid))
            written[dname] = i
        chain = {
            "molecule_type": "protein",
            "chain_ids": [cid],
            "sequence": seq,
            "main_msa_file_paths": [dname],
        }
        hits = chain_templates(templates_dir, seq, out_dir) if (not template_chains or cid in template_chains) else []
        if hits:
            chain["template_cif_paths"] = [f"{TEMPLATE_DIR_NAME}/{h['cif']}" for h in hits]
            chain["template_cif_chain_ids"] = [h["template_chain"] for h in hits]
            log.info("chain %s: %d template(s)", cid, len(hits))
        if overlay is not None and cid in overlay.modifications:
            chain["non_canonical_residues"] = {
                str(pos): code for pos, code in overlay.modifications[cid]
            }
        chains.append(chain)

    if overlay is not None:
        skip_ids = multi_ccd_ids | covalent_ligand_ids
        for ent in overlay.entities:
            if ent.chain_id in skip_ids:
                continue
            if ent.kind in ("dna", "rna"):
                nuc = {
                    "molecule_type": ent.kind,
                    "chain_ids": [ent.chain_id],
                    "sequence": ent.sequence,
                }
                if ent.modifications:
                    nuc["non_canonical_residues"] = {
                        str(pos): code for pos, code in ent.modifications
                    }
                chains.append(nuc)
            elif ent.kind == "ligand":
                lig = {
                    "molecule_type": "ligand",
                    "chain_ids": [ent.chain_id],
                }
                if ent.ccd_codes:
                    lig["ccd_codes"] = list(ent.ccd_codes)
                elif ent.smiles:
                    lig["smiles"] = ent.smiles
                else:
                    msg = f"OpenFold3 cannot represent ligand chain {ent.chain_id}: neither ccdCodes nor smiles specified"
                    if on_unsupported == "error":
                        raise ValueError(
                            msg + ". Pass --drop_unsupported_entities (or --refold_drop_unsupported_entities) to omit it."
                        )
                    log.warning("%s (dropping ligand)", msg)
                    continue
                chains.append(lig)

    return {"queries": {sanitised_name(name): {"chains": chains}}}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--fasta", required=True, help="FASTA file (one record per chain)")
    parser.add_argument("--name", required=True, help="Query name (sanitised; output dir name)")
    parser.add_argument(
        "--a3m",
        nargs="+",
        default=None,
        help="Optional unpaired a3m(s): one per chain in record order (query-only if omitted)",
    )
    parser.add_argument(
        "--pairing-a3m",
        dest="pairing_a3m",
        nargs="+",
        default=None,
        help="Optional species-tagged a3m(s) from msa_taxonomy.py --tool openfold3: one per chain",
    )
    parser.add_argument("--templates-dir", dest="templates_dir", default=None, help="Matched-templates directory (bin/fold/match_templates.py)")
    parser.add_argument("--template-chains", dest="template_chains", nargs="+", default=None, help="Chain ID(s) that may be templated (default: all)")
    parser.add_argument("--spec", default=None, help="Optional AF3 folding-spec JSON to overlay DNA/RNA and single-CCD ligands")
    parser.add_argument("--on-unsupported", dest="on_unsupported", choices=("error", "drop"), default="error",
                        help="How to handle multi-CCD ligands or covalent ligands unsupported by OpenFold3 [default: error]")
    parser.add_argument("--n-target-chains", dest="n_target_chains", type=int, default=None,
                        help="Number of leading target protein chains in --fasta when disambiguating spec chain roles")
    parser.add_argument("--spec-binder-chains", dest="spec_binder_chains", default=None,
                        help="Comma-separated binder chain ID(s) in --spec (empty string for target-only specs)")
    parser.add_argument("-o", "--output", required=True, help="Output JSON path (MSA dirs are written alongside)")
    args = parser.parse_args()

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    spec = make_openfold3_input(
        fasta_path=Path(args.fasta),
        name=args.name,
        out_dir=out_path.parent,
        main_a3m_paths=[Path(p) for p in args.a3m] if args.a3m else None,
        pairing_a3m_paths=[Path(p) for p in args.pairing_a3m] if args.pairing_a3m else None,
        templates_dir=Path(args.templates_dir) if args.templates_dir else None,
        template_chains=args.template_chains,
        spec_path=Path(args.spec) if args.spec else None,
        on_unsupported=args.on_unsupported,
        n_target_chains=args.n_target_chains,
        spec_binder_chains=parse_chain_list(args.spec_binder_chains),
    )
    with open(out_path, "w") as f:
        json.dump(spec, f, indent=2)
    (query,) = spec["queries"].values()
    log.info("Wrote OpenFold3 query JSON (%d chain(s)) to %s", len(query["chains"]), out_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
