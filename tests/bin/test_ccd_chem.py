#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = ["pytest", "biotite", "rdkit"]
# ///

"""
Unit tests for bin/fold/ccd_chem.py, against the real component dictionary.

    uv run --with pytest --with biotite --with rdkit pytest tests/bin/test_ccd_chem.py -q

Skipped where biotite or rdkit are missing. Both are in nf-binder-design-utils
(rdkit arrives with PXMeter), which is where GENERATE_CHAI1_INPUT runs.
"""

import importlib.util
import sys
from pathlib import Path

import pytest

pytest.importorskip("biotite")
pytest.importorskip("rdkit")

_BIN = Path(__file__).resolve().parents[2] / "bin" / "fold"
sys.path.insert(0, str(_BIN))
_spec = importlib.util.spec_from_file_location("ccd_chem", _BIN / "ccd_chem.py")
cc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cc)


@pytest.mark.parametrize("code", ["NAG", "BMA", "MAN", "FUC"])
def test_sugars_are_saccharides(code):
    assert cc.is_saccharide(code)


@pytest.mark.parametrize("code", ["V8P", "ATP", "HEM", "ZN", "MSE"])
def test_non_sugars_are_not_saccharides(code):
    assert not cc.is_saccharide(code)


def test_unknown_code_is_not_in_the_dictionary():
    assert not cc.is_known_ccd("ZZZ9")
    assert cc.ccd_to_smiles("ZZZ9") is None


def test_monatomic_ion_smiles():
    """A CCD entry with no hydrogens at all must not come back as a radical."""
    assert cc.ccd_to_smiles("ZN") == "[Zn+2]"
    assert cc.ccd_to_smiles("MG") == "[Mg+2]"


def test_sugar_smiles_carries_stereochemistry():
    """Without AssignStereochemistryFrom3D a pyranose loses every chiral centre."""
    smiles = cc.ccd_to_smiles("NAG")
    assert smiles is not None
    assert "@" in smiles
    assert smiles.count("@") >= 4


def test_glycolipid_smiles_round_trips_to_the_right_formula():
    """V8P is the 6XNG ligand: 129 CCD atoms, 50 of them heavy."""
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    smiles = cc.ccd_to_smiles("V8P")
    assert smiles is not None
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    assert rdMolDescriptors.CalcMolFormula(mol) == "C40H79NO9"


def test_lookups_are_cached():
    cc.ccd_to_smiles.cache_clear()
    cc.ccd_to_smiles("ATP")
    cc.ccd_to_smiles("ATP")
    assert cc.ccd_to_smiles.cache_info().hits >= 1


def test_heme_builds_smiles_without_valence_crash():
    smiles = cc.ccd_to_smiles("HEM")
    assert smiles is not None and "Fe" in smiles


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-q"]))
