#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biotite",
# ]
# ///

"""
Check that every bond in an AlphaFold3 input JSON names an atom its residue can have.

A bond in `bondedAtomPairs` is `[chain_id, residue_position, atom_name]`, where the
position is 1-based into that chain's sequence (or its `ccdCodes` list). Nothing in the
file enforces that the residue at that position is one the atom belongs to, so an
off-by-N in the numbering produces a spec that parses, converts and folds - against the
wrong residue.

That is not hypothetical. A target cropped to residues 6-180 and written without
`_entity_poly_seq` has a 175-residue sequence whose position 15 is `label_seq_id` 20,
and the three Asn-NAG bonds came out at 20, 42 and 165 - an arginine, an isoleucine and
a leucine. The glycans would have been attached to those.

The check is a lookup against the chemical component dictionary: ARG has no ND2, so the
bond is impossible and the numbering is wrong. It cannot prove a bond is right - the
intended asparagine may be one of several - but it catches a shifted or mismatched
numbering convention, which is how this goes wrong in practice.

Modified and unknown residues (`X` in the sequence) are reported as unchecked rather
than failed: their real component is in `modifications`, which this does not read.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from collections import defaultdict, deque
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

from biotite.sequence import ProteinSequence
from biotite.structure.info import residue as ccd_residue

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
log = logging.getLogger(__name__)

# Entity keys an AF3 spec uses, and whether the entity is a polymer with a sequence.
_POLYMER_KEYS = ("protein", "rna", "dna")


def _chain_ids(entity: dict) -> List[str]:
    ids = entity.get("id")
    return [ids] if isinstance(ids, str) else list(ids or [])


def _mod_map(entity: dict) -> Dict[int, str]:
    mods: Dict[int, str] = {}
    for m in entity.get("modifications") or []:
        pos = m.get("ptmPosition", m.get("basePosition"))
        code = m.get("ptmType", m.get("modificationType"))
        if pos is not None and code:
            mods[int(pos)] = str(code)
    return mods


def index_entities(spec: dict) -> Dict[str, Tuple[str, object, Dict[int, str]]]:
    """{chain_id: (kind, sequence or ccd code list, {pos: mod_ccd})} for every chain in the spec."""
    out: Dict[str, Tuple[str, object, Dict[int, str]]] = {}
    for item in spec.get("sequences", []):
        for key, entity in item.items():
            for chain_id in _chain_ids(entity):
                if key in _POLYMER_KEYS:
                    out[chain_id] = (key, entity.get("sequence", ""), _mod_map(entity))
                elif key == "ligand":
                    codes = entity.get("ccdCodes")
                    if codes:
                        out[chain_id] = ("ligand", list(codes), {})
                    elif entity.get("smiles"):
                        out[chain_id] = ("smiles", entity.get("smiles"), {})
    return out


def component_at(kind: str, content: object, position: int, mods: Optional[Dict[int, str]] = None) -> Optional[str]:
    """The three-letter component code at a 1-based position, or None when unknown."""
    if kind == "smiles":
        return None
    if kind == "ligand":
        codes = content  # type: ignore[assignment]
        if not 1 <= position <= len(codes):
            return None
        return str(codes[position - 1])
    sequence = str(content)
    if not 1 <= position <= len(sequence):
        return None
    if mods and position in mods:
        return mods[position]
    letter = sequence[position - 1]
    if kind != "protein":
        # Nucleic one-letter codes are the component code, modulo the D prefix.
        return letter if kind == "rna" else f"D{letter}"
    if letter == "X":
        return None
    try:
        return ProteinSequence.convert_letter_1to3(letter)
    except (KeyError, ValueError):
        return None


def check(spec: dict) -> Tuple[List[str], List[str]]:
    """(errors, notes) for every bond endpoint in the spec."""
    chains = index_entities(spec)
    errors: List[str] = []
    notes: List[str] = []
    for bond in spec.get("bondedAtomPairs", []) or []:
        for chain_id, raw_position, atom_name in bond:
            position = int(raw_position)
            entry = chains.get(chain_id)
            if entry is None:
                errors.append(f"bond names chain {chain_id}, which the spec has no entity for")
                continue
            kind, content, mods = entry
            if kind == "smiles":
                notes.append(
                    f"{chain_id}:{position}:{atom_name} not checked: SMILES ligand has no CCD dictionary entry"
                )
                continue
            length = len(content)
            if not 1 <= position <= length:
                errors.append(
                    f"{chain_id}:{position}:{atom_name} is outside the chain's "
                    f"{length} residue(s)"
                )
                continue
            component = component_at(kind, content, position, mods)
            if component is None:
                notes.append(
                    f"{chain_id}:{position}:{atom_name} not checked: the residue is "
                    "modified or unknown in the sequence"
                )
                continue
            try:
                atoms = set(ccd_residue(component).atom_name)
            except (KeyError, ValueError):
                notes.append(
                    f"{chain_id}:{position}:{atom_name} not checked: {component} is not "
                    "in the component dictionary"
                )
                continue
            if atom_name not in atoms:
                errors.append(
                    f"{chain_id}:{position}:{atom_name} names an atom {component} does "
                    "not have. The residue numbering in the bonds does not match the "
                    "sequence in the same file."
                )
            else:
                notes.append(f"{chain_id}:{position}:{atom_name} on {component}: ok")
    return errors, notes


def _ligand_ids(item: dict) -> list[str] | None:
    lig = item.get("ligand")
    if not lig:
        return None
    ids = lig.get("id")
    return [ids] if isinstance(ids, str) else list(ids or [])


def _polymer_chain_ids(spec: dict, exclude: Set[str]) -> Set[str]:
    out: Set[str] = set()
    for item in spec.get("sequences", []) or []:
        for kind in ("protein", "dna", "rna"):
            ent = item.get(kind)
            if not ent:
                continue
            ids = ent.get("id")
            for cid in ([ids] if isinstance(ids, str) else list(ids or [])):
                if cid not in exclude:
                    out.add(cid)
    return out


def _reachable(seeds: Set[str], adj: Dict[str, Set[str]], allowed: Optional[Set[str]] = None) -> Set[str]:
    visited = {s for s in seeds if allowed is None or s in allowed}
    queue = deque(visited)
    while queue:
        cur = queue.popleft()
        for nxt in adj.get(cur, ()):
            if nxt in visited or (allowed is not None and nxt not in allowed):
                continue
            visited.add(nxt)
            queue.append(nxt)
    return visited


def _process_binder_chemistry(
    spec: dict,
    binder_chains: set[str],
    apply: bool = True,
) -> list[str]:
    """Detect (and optionally strip) PTMs/bonds on binder chains and ligands exclusively bonded to them."""
    if not binder_chains:
        return []
    reasons: list[str] = []
    for item in list(spec.get("sequences", []) or []):
        prot = item.get("protein")
        if not prot or not prot.get("modifications"):
            continue
        ids = prot.get("id")
        id_list = [ids] if isinstance(ids, str) else list(ids or [])
        if any(cid in binder_chains for cid in id_list):
            reasons.append(
                f"{len(prot['modifications'])} PTM(s) on binder chain(s) {','.join(id_list)}"
            )
            if not apply:
                continue
            if all(cid in binder_chains for cid in id_list):
                log.warning(
                    "Stripping %d PTM(s) on spec binder chain(s) %s so all designs in the "
                    "batch fold the same chemical system",
                    len(prot["modifications"]),
                    ",".join(id_list),
                )
                prot.pop("modifications", None)
            else:
                # Split shared entity so target copies retain PTMs while binder copies do not.
                target_ids = [cid for cid in id_list if cid not in binder_chains]
                binder_ids = [cid for cid in id_list if cid in binder_chains]
                prot["id"] = target_ids[0] if len(target_ids) == 1 else target_ids
                binder_copy = dict(prot)
                binder_copy["id"] = binder_ids[0] if len(binder_ids) == 1 else binder_ids
                binder_copy.pop("modifications", None)
                spec["sequences"].append({"protein": binder_copy})
    bonds = spec.get("bondedAtomPairs") or []
    if bonds:
        kept = []
        removed = 0
        binder_bonded_non_binders: set[str] = set()
        for bond in bonds:
            (c1, _, _), (c2, _, _) = bond
            if c1 in binder_chains or c2 in binder_chains:
                removed += 1
                if c1 not in binder_chains:
                    binder_bonded_non_binders.add(c1)
                if c2 not in binder_chains:
                    binder_bonded_non_binders.add(c2)
            else:
                kept.append(bond)
        if removed:
            all_ligand_ids = [
                cid
                for item in (spec.get("sequences", []) or [])
                for cid in (_ligand_ids(item) or [])
            ]
            ligand_set = set(all_ligand_ids)
            adj: Dict[str, Set[str]] = defaultdict(set)
            for (c1, _, _), (c2, _, _) in kept:
                # Ignore intra-chain bonds (e.g. NAG-NAG inside a multi-sugar glycan) so a
                # ligand detached from all target polymers does not keep itself alive.
                if c1 != c2:
                    adj[c1].add(c2)
                    adj[c2].add(c1)
            non_binder_polymers = _polymer_chain_ids(spec, binder_chains)
            reachable_from_target = _reachable(non_binder_polymers, adj)
            binder_linked_ligands = _reachable(
                binder_bonded_non_binders & ligand_set, adj, allowed=ligand_set
            )
            detached_set = binder_linked_ligands - reachable_from_target
            detached_ligands = [cid for cid in all_ligand_ids if cid in detached_set]

            msg = f"{removed} covalent bond(s) touching binder chain(s) {','.join(sorted(binder_chains))}"
            if detached_ligands:
                msg += f" (with ligand chain(s) {','.join(detached_ligands)} exclusively attached to binder)"
            reasons.append(msg)
            if apply:
                log.warning(
                    "Stripping %d covalent bond(s) touching spec binder chain(s) %s so all "
                    "designs in the batch fold the same chemical system",
                    removed,
                    ",".join(sorted(binder_chains)),
                )
                if detached_set:
                    kept = [
                        b for b in kept
                        if b[0][0] not in detached_set and b[1][0] not in detached_set
                    ]
                if kept:
                    spec["bondedAtomPairs"] = kept
                else:
                    spec.pop("bondedAtomPairs", None)
                if detached_ligands:
                    new_seqs = []
                    for item in spec.get("sequences", []) or []:
                        lig_ids = _ligand_ids(item)
                        if lig_ids is None:
                            new_seqs.append(item)
                            continue
                        remaining = [cid for cid in lig_ids if cid not in detached_set]
                        if not remaining:
                            continue
                        if len(remaining) != len(lig_ids):
                            item["ligand"]["id"] = remaining[0] if len(remaining) == 1 else remaining
                        new_seqs.append(item)
                    spec["sequences"] = new_seqs
                    log.warning(
                        "Stripping detached ligand chain(s) %s exclusively bonded to stripped binder chain(s)",
                        ",".join(detached_ligands),
                    )
    return reasons


def strip_binder_chemistry(spec: dict, binder_chains: set[str]) -> bool:
    """Strip PTMs/bonds on binder chains and ligands exclusively bonded to them."""
    return bool(_process_binder_chemistry(spec, binder_chains, apply=True))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("spec", type=Path, help="AlphaFold3 input JSON")
    parser.add_argument(
        "--report", type=Path, help="Write the per-endpoint result here as JSON"
    )
    parser.add_argument(
        "--strip-binder-chemistry",
        default="",
        help="Comma-separated binder chain IDs whose PTMs/bonds should be stripped from the shared refold spec",
    )
    parser.add_argument(
        "--chain-map",
        type=Path,
        default=None,
        help="Optional JSON mapping author chain IDs to spec label_asym_id for --strip-binder-chemistry",
    )
    parser.add_argument(
        "--on-unsupported",
        choices=("error", "drop"),
        default="error",
        help="When binder chains carry PTMs/bonds: error (default) or strip them cleanly",
    )
    args = parser.parse_args()

    spec = json.loads(args.spec.read_text())
    # Validate bond geometry/residues on the original spec before any binder stripping.
    errors, notes = check(spec)
    stripped_reasons: list[str] = []
    binder_reasons: list[str] = []

    def _write_report() -> None:
        if not args.report:
            return
        payload = {"errors": errors, "notes": notes}
        if stripped_reasons:
            payload["stripped"] = stripped_reasons
        elif binder_reasons:
            payload["binder_chemistry"] = binder_reasons
        args.report.write_text(json.dumps(payload, indent=2) + "\n")

    for note in notes:
        log.info("%s", note)
    for error in errors:
        log.error("%s", error)
    if errors:
        _write_report()
        log.error(
            "%s: %d bond endpoint(s) cannot be right. Refolding from this spec would "
            "attach an entity to the wrong residue.",
            args.spec.name,
            len(errors),
        )
        return 1
    log.info("%s: %d bond endpoint(s) checked, all chemically possible", args.spec.name, len(notes))

    raw_binders = [c.strip() for c in args.strip_binder_chemistry.split(",") if c.strip()]
    if raw_binders and args.chain_map is not None and args.chain_map.exists():
        cmap = json.loads(args.chain_map.read_text())
        if isinstance(cmap, dict):
            expanded: list[str] = []
            for c in raw_binders:
                val = cmap.get(c, c)
                if isinstance(val, list):
                    expanded.extend(str(v) for v in val)
                else:
                    expanded.append(str(val))
            raw_binders = expanded
    binder_set = set(raw_binders)
    if binder_set:
        binder_reasons = _process_binder_chemistry(spec, binder_set, apply=False)
        if binder_reasons:
            if args.on_unsupported == "error":
                _write_report()
                log.error(
                    "%s: representative spec carries binder chemistry (%s) that cannot be "
                    "propagated across designed binders. Pass --refold_drop_unsupported_entities "
                    "to strip binder-only PTMs/bonds and refold without them.",
                    args.spec.name,
                    "; ".join(binder_reasons),
                )
                return 1
            stripped_reasons = _process_binder_chemistry(spec, binder_set, apply=True)
            if stripped_reasons:
                args.spec.write_text(json.dumps(spec, indent=4) + "\n")
    _write_report()
    return 0


if __name__ == "__main__":
    sys.exit(main())
