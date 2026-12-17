#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = ["pytest", "biopython", "gemmi"]
# ///

"""Tests for bin/trim_to_contigs.py ligand preservation."""

import subprocess
import sys
from pathlib import Path

import gemmi

_REPO = Path(__file__).resolve().parents[2]
_SCRIPT = _REPO / "bin" / "trim_to_contigs.py"
_LAT_CIF = _REPO / "tests" / "e2e" / "1lat_dna_multichain" / "1LAT_rfd3.cif"


def test_keep_ligands_preserves_1lat_zinc_ions(tmp_path: Path) -> None:
    pdb_in = tmp_path / "1lat.pdb"
    pdb_out = tmp_path / "trimmed.pdb"
    gemmi.read_structure(str(_LAT_CIF)).write_pdb(str(pdb_in))

    res = subprocess.run(
        [
            sys.executable,
            str(_SCRIPT),
            str(pdb_in),
            "A1-71,/0,B1-74,/0,C1-19,/0,D1-19,/0,40-50,/0,40-50",
            "--keep-ligands",
            "ZN",
            "-o",
            str(pdb_out),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, res.stderr
    st = gemmi.read_structure(str(pdb_out))
    zn_chains = [c.name for c in st[0] if len(c) == 1 and c[0].name == "ZN"]
    assert len(zn_chains) == 4, [(c.name, len(c), c[0].name) for c in st[0]]
