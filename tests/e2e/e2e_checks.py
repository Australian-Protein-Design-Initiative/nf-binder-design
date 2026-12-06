#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
# ]
# ///

"""Shared gemmi and TSV helpers for end-to-end output verification."""

import csv
import json
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import gemmi


def load_tsv(path: Path) -> List[Dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _read_structure(cif_path: Path) -> gemmi.Structure:
    """Read an mmCIF structure, filling default occupancy when an engine omits it."""
    st = gemmi.read_structure(str(cif_path))
    if len(st) > 0:
        return st
    doc = gemmi.cif.read_file(str(cif_path))
    block = doc.sole_block()
    atom_site = block.get_mmcif_category("_atom_site.")
    if atom_site and "occupancy" not in atom_site and atom_site.get("id"):
        # OpenFold3's biotite writer omits _atom_site.occupancy, which causes gemmi to skip models.
        atom_site["occupancy"] = ["1.0"] * len(atom_site["id"])
        block.set_mmcif_category("_atom_site.", atom_site)
        st = gemmi.make_structure_from_block(block)
    return st


def chain_summary(cif_path: Path) -> Dict[str, Tuple[int, List[str]]]:
    """Return {chain_id: (residue_count, [residue_names])} for model 0 of a structure."""
    st = _read_structure(cif_path)
    model = st[0]
    return {
        chain.name: (len(chain), [res.name for res in chain])
        for chain in model
    }


def chain_sequence(cif_path: Path, chain_id: str) -> str:
    """Return the one-letter polymer sequence observed in model 0 for chain_id."""
    st = _read_structure(cif_path)
    chain = st[0][chain_id]
    return gemmi.one_letter_code([res.name for res in chain])


def closest_atom_distance(
    cif_path: Path,
    chain1: str,
    resname1: str,
    atom1: str,
    chain2: str,
    resname2: str,
    atom2: str,
    resnum1: Optional[int] = None,
    resnum2: Optional[int] = None,
) -> float:
    """Measure shortest Euclidean distance (A) between matching atom pairs in model 0."""
    st = _read_structure(cif_path)
    model = st[0]
    c1 = model[chain1]
    c2 = model[chain2]
    atoms1 = [
        r[atom1][0].pos
        for r in c1
        if r.name == resname1 and atom1 in r and (resnum1 is None or r.seqid.num == resnum1)
    ]
    atoms2 = [
        r[atom2][0].pos
        for r in c2
        if r.name == resname2 and atom2 in r and (resnum2 is None or r.seqid.num == resnum2)
    ]
    if not atoms1 or not atoms2:
        raise AssertionError(
            f"Missing atoms in {cif_path.name}: "
            f"{chain1}:{resname1}({resnum1}):{atom1} ({len(atoms1)}) / "
            f"{chain2}:{resname2}({resnum2}):{atom2} ({len(atoms2)})"
        )
    return min(p1.dist(p2) for p1 in atoms1 for p2 in atoms2)


def check_spec_dir(refold_input_dir: Path) -> Tuple[dict, dict, dict, dict, str]:
    """Load refold spec metadata files from <refold>/input/."""
    spec = json.loads((refold_input_dir / "refold_spec.json").read_text())
    bonds = json.loads((refold_input_dir / "refold_spec_bonds.json").read_text())
    drops = json.loads((refold_input_dir / "refold_spec_drops.json").read_text())
    bond_check = json.loads((refold_input_dir / "refold_spec_bond_check.json").read_text())
    dropped_txt = (refold_input_dir / "dropped_chains.txt").read_text().strip()
    return spec, bonds, drops, bond_check, dropped_txt
