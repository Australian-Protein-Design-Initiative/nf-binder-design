#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = ["pytest", "numpy", "biotite"]
# ///

"""Tests for bin/structure_to_pdb.py."""

import subprocess
import sys
from pathlib import Path

_SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "structure_to_pdb.py"


def test_shortens_chai1_long_atom_names(tmp_path: Path) -> None:
    cif = tmp_path / "chai1_ligand.cif"
    pdb_out = tmp_path / "out.pdb"
    cif.write_text(
        "\n".join(
            [
                "data_chai1",
                "loop_",
                "_atom_site.group_PDB",
                "_atom_site.id",
                "_atom_site.type_symbol",
                "_atom_site.label_atom_id",
                "_atom_site.label_comp_id",
                "_atom_site.label_asym_id",
                "_atom_site.label_entity_id",
                "_atom_site.label_seq_id",
                "_atom_site.Cartn_x",
                "_atom_site.Cartn_y",
                "_atom_site.Cartn_z",
                "_atom_site.occupancy",
                "_atom_site.B_iso_or_equiv",
                "_atom_site.auth_seq_id",
                "_atom_site.auth_asym_id",
                "_atom_site.pdbx_PDB_ins_code",
                "_atom_site.pdbx_PDB_model_num",
                "ATOM 1 C CA ALA A 1 1 0.0 0.0 0.0 1.0 90.0 1 A ? 1",
                "HETATM 2 C C10_1 V8P H 2 . 2.0 0.0 0.0 1.0 80.0 1 H ? 1",
                "HETATM 3 C C10_2 V8P H 2 . 3.5 0.0 0.0 1.0 80.0 1 H ? 1",
                "HETATM 4 Zn ZN1_1 ZN G 3 . 5.0 0.0 0.0 1.0 80.0 1 G ? 1",
                "",
            ]
        )
    )
    res = subprocess.run(
        [sys.executable, str(_SCRIPT), str(cif), "-o", str(pdb_out)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, res.stderr
    lines = pdb_out.read_text().splitlines()
    zn_lines = [l for l in lines if " ZN " in l]
    assert len(zn_lines) == 1 and zn_lines[0][12:16].strip() == "ZN", zn_lines
    assert any("V8P" in l for l in lines)
    assert "shortened 3 atom name(s)" in res.stderr
