#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = ["pytest"]
# ///

"""
Unit tests for bin/fold/make_chai1_input.py.

    uv run --with pytest pytest tests/bin/test_make_chai1_input.py -q

The CCD lookups (is_saccharide, ccd_to_smiles) need biotite and rdkit, which are
in nf-binder-design-utils but not necessarily here, so they are stubbed out
rather than skipped: what matters in these tests is which entity type each
component is routed to, not what the component dictionary says about it.
"""

import importlib.util
import json
import sys
from pathlib import Path

import pytest

_BIN = Path(__file__).resolve().parents[2] / "bin" / "fold"
sys.path.insert(0, str(_BIN))
_spec = importlib.util.spec_from_file_location("make_chai1_input", _BIN / "make_chai1_input.py")
mci = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mci)

SEQ_A = "MKTAYIAKQRNNSG"
SEQ_B = "GSHMLEDPV"

SUGARS = {"NAG", "BMA", "MAN", "FUC"}


@pytest.fixture(autouse=True)
def stub_ccd(monkeypatch):
    monkeypatch.setattr(mci, "is_saccharide", lambda code: code in SUGARS)
    monkeypatch.setattr(mci, "is_known_ccd", lambda code: code != "ZZZ")
    monkeypatch.setattr(mci, "ccd_to_smiles", lambda code: None if code == "NOS" else f"SMILES[{code}]")


def _inputs(tmp_path, spec: dict, sequences=(SEQ_A,), on_unsupported="error"):
    fasta = tmp_path / "in.fasta"
    fasta.write_text("".join(f">c{i}\n{s}\n" for i, s in enumerate(sequences)))
    spec_path = tmp_path / "spec.json"
    spec_path.write_text(json.dumps(spec))
    return mci.make_chai1_input(fasta, spec_path, on_unsupported)


def _records(fasta_text: str):
    """[(entity type, name, sequence)] from a Chai-1 FASTA."""
    out = []
    for block in fasta_text.split(">")[1:]:
        header, _, body = block.partition("\n")
        kind, _, label = header.partition("|")
        out.append((kind, label.replace("name=", ""), body.strip()))
    return out


# --- glycan_string -----------------------------------------------------------


def test_glycan_string_single_residue():
    assert mci.glycan_string(["NAG"], []) == "NAG"


def test_glycan_string_linear_chain():
    bonds = [(1, "O4", 2, "C1"), (2, "O4", 3, "C1")]
    assert mci.glycan_string(["NAG", "NAG", "BMA"], bonds) == "NAG(4-1 NAG(4-1 BMA))"


def test_glycan_string_branched():
    bonds = [(1, "O4", 2, "C1"), (2, "O3", 3, "C1"), (2, "O6", 4, "C1")]
    assert mci.glycan_string(["NAG", "BMA", "MAN", "MAN"], bonds) == "NAG(4-1 BMA(3-1 MAN)(6-1 MAN))"


def test_glycan_string_accepts_the_bond_written_backwards():
    """The spec may list the C donor first; the O side is still the parent."""
    assert mci.glycan_string(["NAG", "NAG"], [(2, "C1", 1, "O4")]) == "NAG(4-1 NAG)"


def test_glycan_string_rejects_a_disconnected_residue():
    with pytest.raises(mci.Unsupported, match="exactly one root"):
        mci.glycan_string(["NAG", "NAG"], [])


def test_glycan_string_rejects_two_parents():
    bonds = [(1, "O4", 3, "C1"), (2, "O4", 3, "C1")]
    with pytest.raises(mci.Unsupported, match="more than one parent"):
        mci.glycan_string(["NAG", "NAG", "BMA"], bonds)


def test_glycan_string_rejects_a_non_glycosidic_bond():
    with pytest.raises(mci.Unsupported, match="O-glycosidic"):
        mci.glycan_string(["NAG", "NAG"], [(1, "SG", 2, "SG")])


def test_glycan_string_rejects_a_five_character_ccd():
    with pytest.raises(mci.Unsupported, match="not 3 characters"):
        mci.glycan_string(["NAGXY"], [])


# --- sequence_with_mods ------------------------------------------------------


def test_sequence_with_mods_inlines_the_ccd_code():
    assert mci.sequence_with_mods("ACDEF", [(3, "SEP")]) == "AC(SEP)EF"


def test_sequence_with_mods_rejects_a_position_off_the_end():
    with pytest.raises(mci.Unsupported):
        mci.sequence_with_mods("ACDEF", [(9, "SEP")])


# --- entity routing ----------------------------------------------------------


def test_multi_ccd_entity_becomes_a_glycan(tmp_path):
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": SEQ_A}},
            {"ligand": {"id": "L", "ccdCodes": ["NAG", "NAG"]}},
        ],
        "bondedAtomPairs": [[["L", 1, "O4"], ["L", 2, "C1"]]],
    }
    fasta, restraints, dropped, _names = _inputs(tmp_path, spec)
    assert ("glycan", "B", "NAG(4-1 NAG)") in _records(fasta)
    assert restraints is None  # the only bond is inside the entity
    assert dropped == []


def test_single_sugar_becomes_a_glycan(tmp_path):
    spec = {"sequences": [{"protein": {"id": "A", "sequence": SEQ_A}}, {"ligand": {"id": "L", "ccdCodes": ["NAG"]}}]}
    fasta, _, _, _ = _inputs(tmp_path, spec)
    assert ("glycan", "B", "NAG") in _records(fasta)


def test_free_non_sugar_ccd_becomes_a_smiles_ligand(tmp_path):
    """A free ligand goes through >ligand| so the output mmCIF does not call it a sugar."""
    spec = {"sequences": [{"protein": {"id": "A", "sequence": SEQ_A}}, {"ligand": {"id": "L", "ccdCodes": ["V8P"]}}]}
    fasta, _, _, names = _inputs(tmp_path, spec)
    assert ("ligand", "B", "SMILES[V8P]") in _records(fasta)
    # Chai-1 would otherwise name the residue LIG; run_chai1.py puts the code back.
    assert names == {"B": "V8P"}


def test_a_smiles_entity_needs_no_rename(tmp_path):
    """Nothing to restore when the spec gave a SMILES rather than a CCD code."""
    spec = {"sequences": [{"protein": {"id": "A", "sequence": SEQ_A}}, {"ligand": {"id": "L", "smiles": "CCO"}}]}
    _, _, _, names = _inputs(tmp_path, spec)
    assert names == {}


def test_a_glycan_needs_no_rename(tmp_path):
    """>glycan| residues already carry their CCD codes."""
    spec = {"sequences": [{"protein": {"id": "A", "sequence": SEQ_A}}, {"ligand": {"id": "L", "ccdCodes": ["NAG"]}}]}
    _, _, _, names = _inputs(tmp_path, spec)
    assert names == {}


def test_bonded_non_sugar_ccd_falls_back_to_glycan(tmp_path):
    """>glycan| is the only entity type whose leaving atoms are dropped on bonding."""
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": SEQ_A}},
            {"ligand": {"id": "L", "ccdCodes": ["V8P"]}},
        ],
        "bondedAtomPairs": [[["A", 11, "SG"], ["L", 1, "C1"]]],
    }
    fasta, restraints, _, _ = _inputs(tmp_path, spec)
    assert ("glycan", "B", "V8P") in _records(fasta)
    assert "A,N11@SG,B,@C1,covalent" in restraints


def test_smiles_entity_passes_through(tmp_path):
    spec = {"sequences": [{"protein": {"id": "A", "sequence": SEQ_A}}, {"ligand": {"id": "L", "smiles": "CCO"}}]}
    fasta, _, _, _ = _inputs(tmp_path, spec)
    assert ("ligand", "B", "CCO") in _records(fasta)


def test_nucleic_acid_chain_becomes_a_typed_record(tmp_path):
    spec = {"sequences": [{"protein": {"id": "A", "sequence": SEQ_A}}, {"dna": {"id": "N", "sequence": "ACGT"}}]}
    fasta, _, _, _ = _inputs(tmp_path, spec)
    assert ("dna", "B", "ACGT") in _records(fasta)


def test_modifications_go_inline_in_the_protein_record(tmp_path):
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": SEQ_A, "modifications": [{"ptmType": "SEP", "ptmPosition": 2}]}}
        ]
    }
    fasta, _, _, _ = _inputs(tmp_path, spec)
    kind, name, seq = _records(fasta)[0]
    assert (kind, name) == ("protein", "A")
    assert seq.startswith("M(SEP)T")


# --- bonds and restraints ----------------------------------------------------


def test_protein_glycan_bond_names_the_residue_and_atom(tmp_path):
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": SEQ_A}},
            {"ligand": {"id": "L", "ccdCodes": ["NAG"]}},
        ],
        "bondedAtomPairs": [[["A", 11, "ND2"], ["L", 1, "C1"]]],
    }
    _, restraints, _, _ = _inputs(tmp_path, spec)
    lines = restraints.strip().splitlines()
    assert lines[0].startswith("chainA,res_idxA,chainB,res_idxB,connection_type")
    # SEQ_A[10] is N: Chai-1 wants <residue letter><1-based index>@<atom>, and the
    # non-polymer side leaves the index off entirely for its first residue.
    assert lines[1] == "A,N11@ND2,B,@C1,covalent,1.0,0.0,0.0,fold_spec,bond1"


def test_bond_to_a_deeper_glycan_residue_carries_an_index(tmp_path):
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": SEQ_A}},
            {"ligand": {"id": "L", "ccdCodes": ["NAG", "NAG"]}},
        ],
        "bondedAtomPairs": [[["L", 1, "O4"], ["L", 2, "C1"]], [["A", 11, "ND2"], ["L", 2, "C1"]]],
    }
    _, restraints, _, _ = _inputs(tmp_path, spec)
    assert "A,N11@ND2,B,X2@C1,covalent" in restraints


def test_intra_protein_bond_is_dropped(tmp_path):
    """Chai-1 was not trained on intra-chain bonds and has no input for one."""
    spec = {
        "sequences": [{"protein": {"id": "A", "sequence": SEQ_A}}],
        "bondedAtomPairs": [[["A", 2, "SG"], ["A", 9, "SG"]]],
    }
    _, restraints, dropped, _ = _inputs(tmp_path, spec, on_unsupported="drop")
    assert restraints is None
    assert dropped == ["A:2-9"]


# --- unsupported handling ----------------------------------------------------


def test_unexpressible_entity_errors_by_default(tmp_path):
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": SEQ_A}},
            {"ligand": {"id": "L", "ccdCodes": ["NAG", "NAG"]}},
        ],
        "bondedAtomPairs": [[["L", 1, "SG"], ["L", 2, "SG"]]],
    }
    with pytest.raises(ValueError, match="Chai-1 cannot represent chain B"):
        _inputs(tmp_path, spec)


def test_unexpressible_entity_is_dropped_on_request(tmp_path):
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": SEQ_A}},
            {"ligand": {"id": "L", "ccdCodes": ["NAG", "NAG"]}},
        ],
        "bondedAtomPairs": [[["L", 1, "SG"], ["L", 2, "SG"]]],
    }
    fasta, _restraints, dropped, _names = _inputs(tmp_path, spec, on_unsupported="drop")
    assert dropped == ["L"]
    assert [k for k, _, _ in _records(fasta)] == ["protein"]


def test_a_dropped_chain_takes_its_bonds_with_it(tmp_path):
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": SEQ_A}},
            {"ligand": {"id": "L", "ccdCodes": ["NOS"]}},
        ],
        "bondedAtomPairs": [],
    }
    _fasta, restraints, dropped, _names = _inputs(tmp_path, spec, on_unsupported="drop")
    assert dropped == ["L"]
    assert restraints is None


def test_no_spec_gives_plain_protein_records(tmp_path):
    fasta_path = tmp_path / "in.fasta"
    fasta_path.write_text(f">a\n{SEQ_A}\n>b\n{SEQ_B}\n")
    fasta, restraints, dropped, names = mci.make_chai1_input(fasta_path, None)
    assert _records(fasta) == [("protein", "A", SEQ_A), ("protein", "B", SEQ_B)]
    assert restraints is None and dropped == [] and names == {}


def test_dropped_entity_remaps_later_chain_ids_in_restraints_and_ligand_names(tmp_path):
    """Chai-1 assigns chain letters by FASTA record position, not by name=."""
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": SEQ_A}},
            # Unsupported entity (chain B in overlay) will be dropped
            {"ligand": {"id": "BAD", "ccdCodes": ["NAG", "NAG"]}},
            # Supported entities after it shift from C,D to B,C in Chai-1
            {"ligand": {"id": "GLY", "ccdCodes": ["NAG"]}},
            {"ligand": {"id": "ATP_LIG", "ccdCodes": ["ATP"]}},
        ],
        "bondedAtomPairs": [
            [["BAD", 1, "SG"], ["BAD", 2, "SG"]],
            [["A", 1, "ND2"], ["GLY", 1, "C1"]],
        ],
    }
    fasta, restraints, dropped, names = _inputs(tmp_path, spec, on_unsupported="drop")
    assert dropped == ["BAD"]
    assert [(k, cid) for k, cid, _ in _records(fasta)] == [
        ("protein", "A"),
        ("glycan", "B"),
        ("ligand", "C"),
    ]
    assert names == {"C": "ATP"}
    assert restraints is not None
    # Bond must target shifted chain B, not stale chain C.
    assert "A,M1@ND2,B,@C1,covalent" in restraints


def test_branched_glycan_reordering_remaps_interchain_bond_residue_index(tmp_path):
    """DFS ordering sorts O4 before O6, moving FUC from 2 to 4 and NAG from 3 to 2."""
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": SEQ_A}},
            {"ligand": {"id": "G", "ccdCodes": ["NAG", "FUC", "NAG", "BMA"]}},
        ],
        "bondedAtomPairs": [
            [["G", 1, "O6"], ["G", 2, "C1"]],  # FUC at orig pos 2 -> emitted pos 4
            [["G", 1, "O4"], ["G", 3, "C1"]],  # NAG at orig pos 3 -> emitted pos 2
            [["G", 3, "O4"], ["G", 4, "C1"]],  # BMA at orig pos 4 -> emitted pos 3
            [["A", 1, "ND2"], ["G", 2, "C1"]],  # bond to FUC (orig 2 -> emitted 4)
        ],
    }
    fasta, restraints, dropped, _names = _inputs(tmp_path, spec)
    assert dropped == []
    assert "NAG(4-1 NAG(4-1 BMA))(6-1 FUC)" in fasta
    assert restraints is not None
    assert "A,M1@ND2,B,X4@C1,covalent" in restraints


def test_nucleic_acid_internal_and_cross_chain_bonds_gated(tmp_path):
    for kind, seq, atom in (("dna", "ACGT", "N7"), ("rna", "AUGC", "N7")):
        cross_spec = {
            "sequences": [
                {"protein": {"id": "A", "sequence": SEQ_A}},
                {kind: {"id": "D", "sequence": seq}},
            ],
            "bondedAtomPairs": [[["A", 2, "NZ"], ["D", 3, atom]]],
        }
        with pytest.raises(ValueError, match="nucleic-acid covalent bond"):
            _inputs(tmp_path, cross_spec)

        fasta, restraints, dropped, _names = _inputs(tmp_path, cross_spec, on_unsupported="drop")
        assert (kind, "B", seq) in _records(fasta)
        assert restraints is None
        assert dropped == ["A:2-D:3"]

        internal_spec = {
            "sequences": [
                {"protein": {"id": "A", "sequence": SEQ_A}},
                {kind: {"id": "D", "sequence": seq}},
            ],
            "bondedAtomPairs": [[["D", 1, "O3'"], ["D", 2, "P"]]],
        }
        with pytest.raises(ValueError, match="nucleic-acid covalent bond"):
            _inputs(tmp_path, internal_spec)

        fasta2, restraints2, dropped2, _names2 = _inputs(tmp_path, internal_spec, on_unsupported="drop")
        assert (kind, "B", seq) in _records(fasta2)
        assert restraints2 is None
        assert dropped2 == ["D:1-2"]
