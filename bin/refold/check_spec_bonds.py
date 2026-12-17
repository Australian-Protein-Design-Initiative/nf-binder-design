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
from pathlib import Path
from typing import Dict, List, Optional, Tuple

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


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("spec", type=Path, help="AlphaFold3 input JSON")
    parser.add_argument(
        "--report", type=Path, help="Write the per-endpoint result here as JSON"
    )
    args = parser.parse_args()

    spec = json.loads(args.spec.read_text())
    errors, notes = check(spec)

    if args.report:
        args.report.write_text(
            json.dumps({"errors": errors, "notes": notes}, indent=2) + "\n"
        )
    for note in notes:
        log.info("%s", note)
    for error in errors:
        log.error("%s", error)
    if errors:
        log.error(
            "%s: %d bond endpoint(s) cannot be right. Refolding from this spec would "
            "attach an entity to the wrong residue.",
            args.spec.name,
            len(errors),
        )
        return 1
    log.info("%s: %d bond endpoint(s) checked, all chemically possible", args.spec.name, len(notes))
    return 0


if __name__ == "__main__":
    sys.exit(main())
