#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# ///

"""Summarise per-engine entity, PTM, and covalent-bond handling for a folding spec.

Writes a TSV with one row per selected engine:
    engine    status    dropped_chains    dropped_features    notes

`status` is `protein_only` when no spec (or an empty spec) is provided, `full` when
every spec entity/PTM/bond is carried by that engine, and `partial` otherwise.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

FIELDNAMES = ("engine", "status", "dropped_chains", "dropped_features", "notes")


def _as_id_list(raw) -> List[str]:
    if raw is None:
        return []
    if isinstance(raw, str):
        return [raw]
    return [str(x) for x in raw]


def _unique_ordered(items: Sequence[str]) -> List[str]:
    seen: Set[str] = set()
    out: List[str] = []
    for item in items:
        if item and item not in seen:
            seen.add(item)
            out.append(item)
    return out


def _read_chai_dropped(paths: Optional[Sequence[Path]]) -> Tuple[List[str], List[str]]:
    """Split chai_dropped_chains.txt entries into (chain_ids, bond_descriptors)."""
    chains: List[str] = []
    features: List[str] = []
    if not paths:
        return chains, features
    for path in paths:
        if not path.exists():
            continue
        for raw in path.read_text().splitlines():
            entry = raw.strip()
            if not entry:
                continue
            if ":" in entry:
                features.append(entry)
            else:
                chains.append(entry)
    return _unique_ordered(chains), _unique_ordered(features)


def _spec_inventory(spec: dict) -> dict:
    protein_ids: List[str] = []
    non_protein_ids: List[str] = []
    ligand_ids: Set[str] = set()
    nuc_ids: Set[str] = set()
    smiles_ids: Set[str] = set()
    single_ccd_ligand_ids: List[str] = []
    multi_ccd_ligand_ids: List[str] = []
    malformed_ligand_ids: List[str] = []
    ptm_chains: List[str] = []

    for item in spec.get("sequences", []) or []:
        prot = item.get("protein")
        if prot:
            ids = _as_id_list(prot.get("id"))
            protein_ids.extend(ids)
            if prot.get("modifications"):
                ptm_chains.extend(ids)
        lig = item.get("ligand")
        if lig:
            ids = _as_id_list(lig.get("id"))
            non_protein_ids.extend(ids)
            ligand_ids.update(ids)
            codes = lig.get("ccdCodes") or []
            smiles = lig.get("smiles")
            if codes:
                if len(codes) > 1:
                    multi_ccd_ligand_ids.extend(ids)
                else:
                    single_ccd_ligand_ids.extend(ids)
            elif smiles:
                smiles_ids.update(ids)
            else:
                malformed_ligand_ids.extend(ids)
        for nk in ("dna", "rna"):
            nuc = item.get(nk)
            if nuc:
                ids = _as_id_list(nuc.get("id"))
                non_protein_ids.extend(ids)
                nuc_ids.update(ids)

    bonds = list(spec.get("bondedAtomPairs") or [])
    return {
        "protein_ids": set(protein_ids),
        "non_protein_ids": _unique_ordered(non_protein_ids),
        "ligand_ids": ligand_ids,
        "nuc_ids": nuc_ids,
        "smiles_ids": smiles_ids,
        "single_ccd_ligand_ids": _unique_ordered(single_ccd_ligand_ids),
        "multi_ccd_ligand_ids": _unique_ordered(multi_ccd_ligand_ids),
        "malformed_ligand_ids": _unique_ordered(malformed_ligand_ids),
        "ptm_chains": _unique_ordered(ptm_chains),
        "bonds": bonds,
    }


def _evaluate_engine(
    engine: str,
    inv: Optional[dict],
    chai_dropped_paths: Optional[Sequence[Path]],
) -> Dict[str, str]:
    if inv is None:
        return {
            "engine": engine,
            "status": "protein_only",
            "dropped_chains": "",
            "dropped_features": "",
            "notes": "",
        }

    dropped_chains: List[str] = []
    dropped_features: List[str] = []
    notes: List[str] = []

    if engine in ("af2", "af2_mono"):
        dropped_chains.extend(inv["non_protein_ids"])
        if inv["ptm_chains"]:
            dropped_features.append("PTMs")
        if inv["bonds"]:
            dropped_features.append("bonds")
        if dropped_chains or dropped_features:
            notes.append("protein-only engine")

    elif engine == "openfold3":
        dropped_chains.extend(inv["malformed_ligand_ids"])
        dropped_chains.extend(inv["multi_ccd_ligand_ids"])
        has_nuc_bond = False
        has_poly_bond = False
        for bond in inv["bonds"]:
            (c1, _, _), (c2, _, _) = bond
            if c1 in inv["ligand_ids"] or c2 in inv["ligand_ids"]:
                for cid in (c1, c2):
                    if cid in inv["ligand_ids"]:
                        dropped_chains.append(cid)
            elif c1 in inv["nuc_ids"] or c2 in inv["nuc_ids"]:
                has_nuc_bond = True
                for cid in (c1, c2):
                    if cid in inv["nuc_ids"]:
                        dropped_chains.append(cid)
            else:
                has_poly_bond = True
        if inv["multi_ccd_ligand_ids"]:
            notes.append("multi-CCD ligands unsupported")
        if any(
            c1 in inv["ligand_ids"] or c2 in inv["ligand_ids"]
            for (c1, _, _), (c2, _, _) in inv["bonds"]
        ):
            dropped_features.append("covalent_ligand_bonds")
        if has_nuc_bond:
            dropped_features.append("nucleic_acid_bonds")
        if has_poly_bond:
            dropped_features.append("polymer_bonds")

    elif engine == "chai1":
        if chai_dropped_paths:
            c_chains, c_feats = _read_chai_dropped(chai_dropped_paths)
            dropped_chains.extend(c_chains)
            dropped_features.extend(c_feats)
        else:
            dropped_chains.extend(inv["malformed_ligand_ids"])
            for bond in inv["bonds"]:
                (c1, r1, _), (c2, r2, _) = bond
                if c1 in inv["nuc_ids"] or c2 in inv["nuc_ids"]:
                    desc = f"{c1}:{r1}-{r2}" if c1 == c2 else f"{c1}:{r1}-{c2}:{r2}"
                    dropped_features.append(desc)
                elif c1 == c2 and c1 in inv["protein_ids"]:
                    dropped_features.append(f"{c1}:{r1}-{r2}")
                elif c1 in inv["smiles_ids"] or c2 in inv["smiles_ids"]:
                    for cid in (c1, c2):
                        if cid in inv["smiles_ids"]:
                            dropped_chains.append(cid)
        bonded_single_ccd = [
            cid
            for cid in inv["single_ccd_ligand_ids"]
            if any(
                c1 != c2 and (c1 == cid or c2 == cid)
                for (c1, _, _), (c2, _, _) in inv["bonds"]
            )
        ]
        if inv["single_ccd_ligand_ids"]:
            notes.append("single-CCD ligands converted to SMILES/glycan")
        if bonded_single_ccd:
            notes.append(
                f"bonded non-sugar ligand(s) {','.join(bonded_single_ccd)} emitted as glycan"
            )

    elif engine in ("boltz", "protenix", "rf3"):
        dropped_chains.extend(inv["malformed_ligand_ids"])
        smiles_bonds = [
            bond
            for bond in inv["bonds"]
            if bond[0][0] in inv["smiles_ids"] or bond[1][0] in inv["smiles_ids"]
        ]
        if smiles_bonds:
            dropped_features.append("smiles_bonds")
            notes.append("covalent bonds on SMILES ligands unsupported")
        if engine == "rf3" and inv["multi_ccd_ligand_ids"]:
            notes.append("multi-CCD ligands split into per-residue CCD components")

    else:
        # af3, esmfold2, esmfold2_fast carry the full AF3 spec.
        dropped_chains.extend(inv["malformed_ligand_ids"])

    if inv["malformed_ligand_ids"]:
        notes.append("ligand missing ccdCodes and smiles")

    dropped_chains = _unique_ordered(dropped_chains)
    dropped_features = _unique_ordered(dropped_features)
    notes = _unique_ordered(notes)
    status = "partial" if (dropped_chains or dropped_features) else "full"
    return {
        "engine": engine,
        "status": status,
        "dropped_chains": ",".join(dropped_chains),
        "dropped_features": ",".join(dropped_features),
        "notes": "; ".join(notes),
    }


def build_entity_report(
    methods: Sequence[str],
    spec_path: Optional[Path] = None,
    chai_dropped_paths: Optional[Sequence[Path]] = None,
) -> List[Dict[str, str]]:
    inv = None
    if spec_path is not None and spec_path.exists() and spec_path.stat().st_size > 0:
        spec = json.loads(spec_path.read_text())
        if isinstance(spec, dict) and (spec.get("sequences") or spec.get("bondedAtomPairs")):
            inv = _spec_inventory(spec)
    return [_evaluate_engine(m, inv, chai_dropped_paths) for m in methods if m]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spec", default=None, help="Optional AF3 folding-spec JSON.")
    parser.add_argument("--methods", required=True, help="Comma-separated engine names.")
    parser.add_argument(
        "--chai-dropped",
        dest="chai_dropped",
        nargs="*",
        default=None,
        help="Optional chai_dropped_chains.txt file(s) emitted by GENERATE_CHAI1_INPUT.",
    )
    parser.add_argument("-o", "--output", required=True, help="Output TSV path.")
    args = parser.parse_args()

    methods = [m.strip() for m in args.methods.split(",") if m.strip()]
    spec_path = Path(args.spec) if args.spec else None
    chai_paths = [Path(p) for p in args.chai_dropped] if args.chai_dropped else None
    rows = build_entity_report(methods, spec_path=spec_path, chai_dropped_paths=chai_paths)

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDNAMES, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
