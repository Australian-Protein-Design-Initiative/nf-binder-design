#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = ["pytest", "biopython"]
# ///

"""Tests for bin/rfd3/gemmi_list_chains.py polymer filtering and contig ordering."""

import importlib.util
from pathlib import Path

_MODPATH = Path(__file__).resolve().parents[2] / "bin" / "rfd3" / "gemmi_list_chains.py"
_spec = importlib.util.spec_from_file_location("gemmi_list_chains", _MODPATH)
glc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(glc)


def _pdb_ligand_before_polymers(path: Path) -> None:
    path.write_text(
        "HETATM    1 ZN    ZN A   1       0.000   0.000   0.000  1.00 50.00          ZN\n"
        "ATOM      2  CA  ALA C   1       5.000   0.000   0.000  1.00 50.00           C\n"
        "ATOM      3  CA  GLY D   1      10.000   0.000   0.000  1.00 50.00           C\n"
        "HETATM    4  O5'  DA B   1      15.000   0.000   0.000  1.00 50.00           O\n"
        "END\n"
    )


def test_polymers_only_excludes_early_sorting_ligand_chain(tmp_path: Path) -> None:
    pdb = tmp_path / "lig_first.pdb"
    _pdb_ligand_before_polymers(pdb)
    # Polymer chains C, D, B are retained; ligand-only chain A is excluded.
    assert glc.gemmi_list_chains(pdb, polymers_only=True) == ["C", "D", "B"]


def test_contigs_orders_polymers_by_first_appearance_not_alphabetically(tmp_path: Path) -> None:
    pdb = tmp_path / "lig_first.pdb"
    _pdb_ligand_before_polymers(pdb)
    # Non-alphabetical contig puts C before B, then remaining polymer D.
    ordered = glc.gemmi_list_chains(
        pdb,
        polymers_only=True,
        contigs="[40-60/0 C1-1/0 B1-1/0 D1-1/0]",
    )
    assert ordered == ["C", "B", "D"]


def test_contigs_excludes_ligand_even_if_mentioned_with_trailing_digits(tmp_path: Path) -> None:
    pdb = tmp_path / "lig_first.pdb"
    _pdb_ligand_before_polymers(pdb)
    ordered = glc.gemmi_list_chains(
        pdb,
        polymers_only=True,
        contigs="C1-1/0,A1-1/0,B1-1/0",
    )
    assert ordered == ["C", "B", "D"]
