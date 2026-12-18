#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = ["pytest", "biopython"]
# ///

"""Tests for bin/pdb_to_fasta.py --prefer-entity-seq on crystal mmCIFs."""

import gzip
import importlib.util
from pathlib import Path

_MODPATH = Path(__file__).resolve().parents[2] / "bin" / "pdb_to_fasta.py"
_spec = importlib.util.spec_from_file_location("pdb_to_fasta", _MODPATH)
p2f = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(p2f)

_CIF_WITH_MISSING_RES_AND_PTM = """data_test
_entry.id test
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 'polypeptide(L)' A,B
2 polydeoxyribonucleotide C
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 GLY
1 2 SEP
1 2 SER
1 3 ALA
1 4 VAL
2 1 DA
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA . ALA A 1 3 ? 0.0 0.0 0.0 1.0 20.0 3 A 1
ATOM 2 C CA . VAL A 1 4 ? 3.8 0.0 0.0 1.0 20.0 4 A 1
ATOM 3 C CA . ALA B 1 3 ? 8.0 0.0 0.0 1.0 20.0 3 B 1
ATOM 4 C C1' . DA C 2 1 ? 12.0 0.0 0.0 1.0 20.0 1 C 1
"""


def test_prefer_entity_seq_includes_unobserved_residues_and_deduplicates_heterogeneity(tmp_path: Path) -> None:
    cif = tmp_path / "missing.cif.gz"
    with gzip.open(cif, "wt") as fh:
        fh.write(_CIF_WITH_MISSING_RES_AND_PTM)

    # Default behaviour keeps coordinate-only sequences for refold consistency.
    obs = p2f.get_chain_sequences(str(cif), prefer_entity_seq=False)
    assert obs == {"A": "AV", "B": "A"}

    # --prefer-entity-seq preserves unobserved N-terminal residues + SEP parent S and drops DNA.
    full = p2f.get_chain_sequences(str(cif), prefer_entity_seq=True)
    assert full == {"A": "GSAV", "B": "GSAV"}


def test_prefer_entity_seq_falls_back_when_entity_poly_seq_missing(tmp_path: Path) -> None:
    cif = tmp_path / "no_poly_seq.cif"
    cif.write_text(
        "data_test\n"
        "_entry.id test\n"
        "loop_\n"
        "_atom_site.group_PDB\n"
        "_atom_site.id\n"
        "_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n"
        "_atom_site.label_alt_id\n"
        "_atom_site.label_comp_id\n"
        "_atom_site.label_asym_id\n"
        "_atom_site.label_entity_id\n"
        "_atom_site.label_seq_id\n"
        "_atom_site.pdbx_PDB_ins_code\n"
        "_atom_site.Cartn_x\n"
        "_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n"
        "_atom_site.occupancy\n"
        "_atom_site.B_iso_or_equiv\n"
        "_atom_site.auth_seq_id\n"
        "_atom_site.auth_asym_id\n"
        "_atom_site.pdbx_PDB_model_num\n"
        "ATOM 1 C CA . ALA A 1 1 ? 0.0 0.0 0.0 1.0 20.0 1 A 1\n"
    )
    assert p2f.get_chain_sequences(str(cif), prefer_entity_seq=True) == {"A": "A"}


def test_prefer_entity_seq_recovers_placeholder_strand_ids_from_atom_site(tmp_path: Path) -> None:
    cif = tmp_path / "placeholder_strands.cif"
    cif.write_text(
        "data_test\n"
        "_entry.id test\n"
        "loop_\n"
        "_entity_poly.entity_id\n"
        "_entity_poly.type\n"
        "_entity_poly.pdbx_strand_id\n"
        "1 'polypeptide(L)' ?\n"
        "2 'polypeptide(L)' .\n"
        "loop_\n"
        "_entity_poly_seq.entity_id\n"
        "_entity_poly_seq.num\n"
        "_entity_poly_seq.mon_id\n"
        "1 1 GLY\n"
        "1 2 ALA\n"
        "1 3 VAL\n"
        "2 1 SER\n"
        "2 2 LEU\n"
        "loop_\n"
        "_atom_site.group_PDB\n"
        "_atom_site.id\n"
        "_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n"
        "_atom_site.label_alt_id\n"
        "_atom_site.label_comp_id\n"
        "_atom_site.label_asym_id\n"
        "_atom_site.label_entity_id\n"
        "_atom_site.label_seq_id\n"
        "_atom_site.pdbx_PDB_ins_code\n"
        "_atom_site.Cartn_x\n"
        "_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n"
        "_atom_site.occupancy\n"
        "_atom_site.B_iso_or_equiv\n"
        "_atom_site.auth_seq_id\n"
        "_atom_site.auth_asym_id\n"
        "_atom_site.pdbx_PDB_model_num\n"
        "ATOM 1 C CA . ALA A 1 2 ? 0.0 0.0 0.0 1.0 20.0 2 A 1\n"
        "ATOM 2 C CA . LEU B 2 2 ? 5.0 0.0 0.0 1.0 20.0 2 B 1\n"
    )
    seqs = p2f.get_chain_sequences(str(cif), prefer_entity_seq=True)
    assert "?" not in seqs and "." not in seqs
    assert seqs == {"A": "GAV", "B": "SL"}


def test_complex_structures_matches_7zkm_full_entity_lengths(tmp_path: Path) -> None:
    import subprocess
    import sys

    repo = Path(__file__).resolve().parents[2]
    cif_7zkm = repo / "tests" / "e2e" / "pdb_traps" / "7ZKM.cif.gz"
    if not cif_7zkm.exists():
        return
    binders_out = tmp_path / "binders.fasta"
    targets_out = tmp_path / "targets.fasta"
    chains_out = tmp_path / "chains.tsv"
    res = subprocess.run(
        [
            sys.executable,
            str(repo / "bin" / "pulldown" / "complex_structures.py"),
            str(cif_7zkm),
            "--binder-chains", "L",
            "--target-chains", "H",
            "--binders-out", str(binders_out),
            "--targets-out", str(targets_out),
            "--chains-out", str(chains_out),
        ],
        capture_output=True, text=True, check=False,
    )
    assert res.returncode == 0, res.stderr
    b_seq = "".join(line.strip() for line in binders_out.read_text().splitlines() if not line.startswith(">"))
    t_seq = "".join(line.strip() for line in targets_out.read_text().splitlines() if not line.startswith(">"))
    assert len(b_seq) == 36
    assert len(t_seq) == 259


def test_prefer_entity_seq_handles_partial_absent_and_corrupted_entity_metadata(tmp_path: Path) -> None:
    # 1. Partial strand field (A,?) recovers B without dropping it or using placeholder.
    partial_cif = tmp_path / "partial.cif"
    partial_cif.write_text(
        "data_test\n"
        "_entry.id test\n"
        "loop_\n"
        "_entity_poly.entity_id\n"
        "_entity_poly.type\n"
        "_entity_poly.pdbx_strand_id\n"
        "1 'polypeptide(L)' A,?\n"
        "loop_\n"
        "_entity_poly_seq.entity_id\n"
        "_entity_poly_seq.num\n"
        "_entity_poly_seq.mon_id\n"
        "1 1 GLY\n"
        "1 2 ALA\n"
        "1 3 VAL\n"
        "loop_\n"
        "_atom_site.group_PDB\n"
        "_atom_site.id\n"
        "_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n"
        "_atom_site.label_alt_id\n"
        "_atom_site.label_comp_id\n"
        "_atom_site.label_asym_id\n"
        "_atom_site.label_entity_id\n"
        "_atom_site.label_seq_id\n"
        "_atom_site.pdbx_PDB_ins_code\n"
        "_atom_site.Cartn_x\n"
        "_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n"
        "_atom_site.occupancy\n"
        "_atom_site.B_iso_or_equiv\n"
        "_atom_site.auth_seq_id\n"
        "_atom_site.auth_asym_id\n"
        "_atom_site.pdbx_PDB_model_num\n"
        "ATOM 1 C CA . ALA A 1 2 ? 0.0 0.0 0.0 1.0 20.0 2 A 1\n"
        "ATOM 2 C CA . VAL B 1 3 ? 5.0 0.0 0.0 1.0 20.0 3 B 1\n"
    )
    assert p2f.get_chain_sequences(str(partial_cif), prefer_entity_seq=True) == {"A": "GAV", "B": "GAV"}

    # 2. Absent _entity_poly.pdbx_strand_id column recovers chains via _atom_site with full entity_poly_seq.
    absent_cif = tmp_path / "absent_strand.cif"
    absent_cif.write_text(
        partial_cif.read_text()
        .replace("_entity_poly.pdbx_strand_id\n", "")
        .replace("1 'polypeptide(L)' A,?\n", "1 'polypeptide(L)'\n")
    )
    assert p2f.get_chain_sequences(str(absent_cif), prefer_entity_seq=True) == {"A": "GAV", "B": "GAV"}

    # 3. Corrupted RFD4-like _entity_poly grouping binder+target or DNA uses observed protein sequences cleanly.
    corrupt_cif = tmp_path / "corrupt_rfd4.cif"
    corrupt_cif.write_text(
        "data_rfd4\n"
        "_entry.id rfd4\n"
        "loop_\n"
        "_entity_poly.entity_id\n"
        "_entity_poly.type\n"
        "_entity_poly.pdbx_strand_id\n"
        "0 'polypeptide(L)' B,C\n"
        "1 'polypeptide(L)' A,D\n"
        "loop_\n"
        "_entity_poly_seq.entity_id\n"
        "_entity_poly_seq.num\n"
        "_entity_poly_seq.mon_id\n"
        "0 1 SER\n"
        "0 2 GLU\n"
        "1 1 MET\n"
        "1 2 ALA\n"
        "loop_\n"
        "_atom_site.group_PDB\n"
        "_atom_site.id\n"
        "_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n"
        "_atom_site.label_alt_id\n"
        "_atom_site.label_comp_id\n"
        "_atom_site.label_asym_id\n"
        "_atom_site.label_entity_id\n"
        "_atom_site.label_seq_id\n"
        "_atom_site.pdbx_PDB_ins_code\n"
        "_atom_site.Cartn_x\n"
        "_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n"
        "_atom_site.occupancy\n"
        "_atom_site.B_iso_or_equiv\n"
        "_atom_site.auth_seq_id\n"
        "_atom_site.auth_asym_id\n"
        "_atom_site.pdbx_PDB_model_num\n"
        "ATOM 1 C CA . SER B 0 1 ? 0.0 0.0 0.0 1.0 20.0 1 B 1\n"
        "ATOM 2 C CA . GLU B 0 2 ? 3.8 0.0 0.0 1.0 20.0 2 B 1\n"
        "ATOM 3 C CA . TRP C 0 1 ? 8.0 0.0 0.0 1.0 20.0 1 C 1\n"
        "ATOM 4 C CA . TYR C 0 2 ? 11.8 0.0 0.0 1.0 20.0 2 C 1\n"
        "ATOM 5 C CA . MET A 1 1 ? 15.0 0.0 0.0 1.0 20.0 1 A 1\n"
        "ATOM 6 C CA . ALA A 1 2 ? 18.8 0.0 0.0 1.0 20.0 2 A 1\n"
        "ATOM 7 C C1' . DA D 1 1 ? 22.0 0.0 0.0 1.0 20.0 1 D 1\n"
    )
    assert p2f.get_chain_sequences(str(corrupt_cif), prefer_entity_seq=True) == {
        "B": "SE",
        "C": "WY",
        "A": "MA",
    }
