"""Unit tests for bin/fold/run_esmfold2.py's input building and output shaping.

These cover the parts that run without the esm package / a GPU: FASTA+a3m
pairing, the mmCIF B-factor read-back that feeds ipsae.py's atom_plddts, and the
chain-pair ipTM matrix.
"""

import sys
from pathlib import Path

import pytest

BIN = Path(__file__).resolve().parents[2] / "bin" / "fold"
sys.path.insert(0, str(BIN))

import run_esmfold2 as r2  # noqa: E402


def write(tmp_path: Path, name: str, text: str) -> Path:
    p = tmp_path / name
    p.write_text(text)
    return p


# --- build_chain_specs ---------------------------------------------------------


def test_single_chain_with_a3m(tmp_path):
    fasta = write(tmp_path, "q.fasta", ">A\nPEPTIDE\n")
    a3m = write(tmp_path, "a.a3m", ">query\nPEPTIDE\n>hit key=9606\nPEPTIDA\n")
    specs = r2.build_chain_specs(fasta, [a3m])
    assert [s.chain_id for s in specs] == ["A"]
    assert specs[0].sequence == "PEPTIDE"
    assert specs[0].a3m == a3m


def test_chain_ids_follow_fasta_record_order(tmp_path):
    fasta = write(tmp_path, "q.fasta", ">target\nPEPTIDE\n>binder\nMKV\n")
    a3m_a = write(tmp_path, "a.a3m", ">q\nPEPTIDE\n")
    a3m_b = write(tmp_path, "b.a3m", ">q\nMKV\n")
    specs = r2.build_chain_specs(fasta, [a3m_a, a3m_b])
    assert [(s.chain_id, s.sequence) for s in specs] == [("A", "PEPTIDE"), ("B", "MKV")]


def test_single_sequence_ignores_a3ms(tmp_path):
    fasta = write(tmp_path, "q.fasta", ">A\nPEPTIDE\n")
    a3m = write(tmp_path, "a.a3m", ">query\nPEPTIDE\n")
    specs = r2.build_chain_specs(fasta, [a3m], single_sequence=True)
    assert specs[0].a3m is None


def test_no_a3m_given_is_single_sequence(tmp_path):
    fasta = write(tmp_path, "q.fasta", ">A\nPEPTIDE\n")
    assert r2.build_chain_specs(fasta, None)[0].a3m is None


def test_query_mismatch_raises(tmp_path):
    fasta = write(tmp_path, "q.fasta", ">A\nPEPTIDE\n")
    a3m = write(tmp_path, "a.a3m", ">wrong\nWWWWWWW\n")
    with pytest.raises(ValueError, match="does not match the FASTA sequence"):
        r2.build_chain_specs(fasta, [a3m])


def test_gapped_query_row_is_accepted(tmp_path):
    """The a3m query may carry gaps; they are stripped before comparison."""
    fasta = write(tmp_path, "q.fasta", ">A\nPEPTIDE\n")
    a3m = write(tmp_path, "a.a3m", ">query\nPEP-TIDE\n")
    assert r2.build_chain_specs(fasta, [a3m])[0].a3m == a3m


def test_wrong_a3m_count_raises(tmp_path):
    fasta = write(tmp_path, "q.fasta", ">A\nPEPTIDE\n>B\nMKV\n")
    a3m = write(tmp_path, "a.a3m", ">q\nPEPTIDE\n")
    with pytest.raises(ValueError, match="one per chain"):
        r2.build_chain_specs(fasta, [a3m])


def test_empty_a3m_falls_back_to_single_sequence(tmp_path):
    fasta = write(tmp_path, "q.fasta", ">A\nPEPTIDE\n")
    a3m = write(tmp_path, "a.a3m", "")
    assert r2.build_chain_specs(fasta, [a3m])[0].a3m is None


def test_empty_fasta_raises(tmp_path):
    with pytest.raises(ValueError, match="No FASTA records"):
        r2.build_chain_specs(write(tmp_path, "q.fasta", ""), None)


# --- atom_plddts_from_cif ------------------------------------------------------


CIF = """data_pred
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
ATOM 1 N MET A 1 1.0 2.0 3.0 1.0 85.5
ATOM 2 CA MET A 1 1.5 2.5 3.5 1.0 86.0
ATOM 3 C MET A 1 2.0 3.0 4.0 1.0 87.25
#
"""


def test_atom_plddts_in_serial_order():
    assert r2.atom_plddts_from_cif(CIF) == [85.5, 86.0, 87.25]


def test_atom_plddts_indexed_from_lowest_serial():
    """ipsae.py subtracts the lowest serial, so a file starting at 5 must align."""
    shifted = CIF.replace("ATOM 1 N", "ATOM 5 N").replace("ATOM 2 CA", "ATOM 6 CA").replace("ATOM 3 C", "ATOM 7 C")
    assert r2.atom_plddts_from_cif(shifted) == [85.5, 86.0, 87.25]


def test_atom_plddts_without_b_factor_column_raises():
    broken = CIF.replace("_atom_site.B_iso_or_equiv\n", "")
    with pytest.raises(ValueError, match="B_iso_or_equiv"):
        r2.atom_plddts_from_cif(broken)


def test_atom_plddts_without_loop_raises():
    with pytest.raises(ValueError, match="_atom_site loop"):
        r2.atom_plddts_from_cif("data_pred\n#\n")


# --- chain_pair_iptm_matrix ----------------------------------------------------


class FakeTensor:
    def __init__(self, values):
        self._values = values

    def tolist(self):
        return self._values


def test_chain_pair_iptm_matrix_roundtrip():
    matrix = r2.chain_pair_iptm_matrix(FakeTensor([[0.0, 0.8], [0.8, 0.0]]), 2)
    assert matrix == [[0.0, 0.8], [0.8, 0.0]]


def test_chain_pair_iptm_matrix_none():
    assert r2.chain_pair_iptm_matrix(None, 2) is None


# --- relabel_ligand_residues ---------------------------------------------------
#
# ESMFold2's to_mmcif() writes the first residue's component code and sequence
# number for every atom of a ligand chain. On a real 6XNG refold that gave 39
# atoms of "NAG 1" for a chain whose atoms are NAG, NAG and BMA in that order -
# the coordinates right and the chemistry misstated. The atom names below are
# that chain's, copied from the run; O1 is absent from each because the chain
# carries a covalent bond and a bonded residue loses its leaving atoms.

NAG_ATOMS = ["C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "N2", "O3", "O4", "O5", "O6", "O7"]
BMA_ATOMS = ["C1", "C2", "C3", "C4", "C5", "C6", "O2", "O3", "O4", "O5", "O6"]

ATOM_SITE_TAGS = [
    "group_PDB", "type_symbol", "label_atom_id", "label_alt_id", "label_comp_id",
    "label_asym_id", "label_seq_id", "pdbx_PDB_ins_code", "auth_seq_id",
    "auth_comp_id", "auth_asym_id", "auth_atom_id", "B_iso_or_equiv", "occupancy",
    "label_entity_id", "Cartn_x", "Cartn_y", "Cartn_z", "pdbx_PDB_model_num", "id",
]


def ligand_cif(rows):
    """An mmCIF whose _atom_site loop holds `rows` of (atom_name, chain, comp)."""
    lines = ["data_test\n", "#\n", "loop_\n"]
    lines += [f"_atom_site.{t} \n" for t in ATOM_SITE_TAGS]
    for serial, (atom, chain, comp) in enumerate(rows, start=1):
        lines.append(" ".join([
            "HETATM", atom[0], atom, ".", comp, chain, "1", ".", "1", comp, chain, atom,
            "72.52", "1.0", "5", "1.000", "2.000", "3.000", "1", str(serial),
        ]) + "\n")
    return "".join(lines)


def read_ligand_labels(cif_text):
    """[(comp, seq_id)] per atom row, with label and auth checked to agree."""
    i_comp, i_seq, i_auth_seq, i_auth_comp = 4, 6, 8, 9
    out = []
    for line in cif_text.splitlines():
        if not line.startswith("HETATM"):
            continue
        f = line.split()
        assert f[i_comp] == f[i_auth_comp], "label and auth comp ids disagree"
        assert f[i_seq] == f[i_auth_seq], "label and auth seq ids disagree"
        out.append((f[i_comp], f[i_seq]))
    return out


def test_a_nag_nag_bma_glycan_gets_three_residues():
    rows = (
        [(a, "G", "NAG") for a in NAG_ATOMS]
        + [(a, "G", "NAG") for a in NAG_ATOMS]
        + [(a, "G", "NAG") for a in BMA_ATOMS]
    )
    plan = {"G": [("NAG", 14), ("NAG", 14), ("BMA", 11)]}
    got = read_ligand_labels(r2.relabel_ligand_residues(ligand_cif(rows), plan))
    assert got[:14] == [("NAG", "1")] * 14
    assert got[14:28] == [("NAG", "2")] * 14
    assert got[28:] == [("BMA", "3")] * 11


def test_a_chain_with_no_plan_is_untouched():
    rows = [(a, "E", "NAG") for a in NAG_ATOMS]
    got = r2.relabel_ligand_residues(ligand_cif(rows), {"G": [("NAG", 14)]})
    assert read_ligand_labels(got) == [("NAG", "1")] * 14


def test_an_empty_plan_returns_the_file_unchanged():
    text = ligand_cif([(a, "G", "NAG") for a in NAG_ATOMS])
    assert r2.relabel_ligand_residues(text, {}) == text


def test_more_atoms_than_the_plan_accounts_for_leaves_the_rest_alone():
    rows = [(a, "G", "NAG") for a in NAG_ATOMS] * 2
    got = read_ligand_labels(r2.relabel_ligand_residues(ligand_cif(rows), {"G": [("BMA", 14)]}))
    assert got[:14] == [("BMA", "1")] * 14
    assert got[14:] == [("NAG", "1")] * 14


def test_relabelling_keeps_the_b_factors_readable():
    # atom_plddts_from_cif indexes by _atom_site.id, which the rewrite must not move.
    rows = [(a, "G", "NAG") for a in NAG_ATOMS] + [(a, "G", "NAG") for a in BMA_ATOMS]
    text = ligand_cif(rows)
    before = r2.atom_plddts_from_cif(text)
    after = r2.atom_plddts_from_cif(
        r2.relabel_ligand_residues(text, {"G": [("NAG", 14), ("BMA", 11)]})
    )
    assert before == after
