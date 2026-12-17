#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# ///

"""
Chemical Component Dictionary lookups the fold-spec writers need.

A folding spec names its non-polymer entities by CCD code, which is what AF3,
Protenix, OpenFold3 and Boltz all take directly. Chai-1 is the exception: its
only CCD-aware entity is `>glycan|`, and `>ligand|` wants a SMILES string
(`get_lig_residues(smiles=...)` has no CCD lookup). So the Chai-1 writer has to
answer two questions this module exists to answer:

  - Is this component a sugar? Sugars belong in a `>glycan|` record; anything
    else written there is labelled a saccharide in the output mmCIF.
  - What is its SMILES? Built from the CCD's own atom and bond tables, with bond
    orders and formal charges as deposited, so nothing is perceived from
    coordinates. Stereochemistry is read off the ideal conformer, which is why
    `AssignStereochemistryFrom3D` runs before the hydrogens come off - without it
    every sugar comes out without its anomeric centre.

biotite ships the CCD, and rdkit arrives with PXMeter, so both are already in
nf-binder-design-utils. Nothing here is imported by the engine-side scripts,
which run in images that have neither.
"""

from __future__ import annotations

import logging
from functools import lru_cache
from typing import Optional

log = logging.getLogger(__name__)


@lru_cache(maxsize=None)
def ccd_component_type(code: str) -> str:
    """The CCD `_chem_comp.type` string, e.g. 'D-saccharide, beta linking'. '' if unknown."""
    from biotite.structure.info.ccd import get_from_ccd

    column = get_from_ccd("chem_comp", code, "type")
    if column is None:
        return ""
    # get_from_ccd returns a column, not a category, once a column name is given.
    return str(column.as_array()[0])  # type: ignore[union-attr]


def is_saccharide(code: str) -> bool:
    """True for CCD components whose type names them a sugar ring."""
    return "saccharide" in ccd_component_type(code).lower()


def is_known_ccd(code: str) -> bool:
    return bool(ccd_component_type(code))


@lru_cache(maxsize=None)
def ccd_to_smiles(code: str) -> Optional[str]:
    """Canonical isomeric SMILES for a CCD component, or None if it cannot be built."""
    try:
        import biotite.interface.rdkit as biotite_rdkit
        from biotite.structure.info import residue as ccd_residue
        from rdkit import Chem
    except ImportError as exc:  # pragma: no cover - container-only dependency
        log.error("CCD -> SMILES needs biotite and rdkit: %s", exc)
        return None

    try:
        atoms = ccd_residue(code)
    except Exception as exc:
        log.error("%s is not in the component dictionary: %s", code, exc)
        return None

    try:
        import numpy as np

        # explicit_hydrogen says the structure's hydrogens are all present. Most CCD
        # entries carry them, but a monatomic ion has none at all, and claiming
        # otherwise leaves rdkit free to read the missing ones as radicals.
        has_hydrogen = bool(np.isin(atoms.element, ["H", "D"]).any())
        mol = biotite_rdkit.to_mol(atoms, explicit_hydrogen=has_hydrogen)
        try:
            Chem.SanitizeMol(mol)
        except Exception:
            # Metal-coordinated / hypervalent entries (e.g. HEM, SF4, FES) fail strict
            # valence checks; sanitize without valence property validation so they still
            # yield a valid SMILES.
            Chem.SanitizeMol(
                mol,
                sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES,
            )
        # Only perceive 3D stereochemistry when the conformer has finite, non-degenerate coordinates.
        coords = atoms.coord
        if coords is not None and len(coords) > 0 and np.isfinite(coords).all() and float(np.ptp(coords)) > 1e-3:
            Chem.AssignStereochemistryFrom3D(mol)
        mol_no_h = Chem.RemoveHs(mol, sanitize=False)
        smiles = Chem.MolToSmiles(mol_no_h)
    except Exception as exc:
        log.error("could not build a SMILES for %s: %s", code, exc)
        return None

    if not smiles:
        return None
    return smiles
