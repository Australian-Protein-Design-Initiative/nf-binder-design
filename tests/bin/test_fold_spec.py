"""The spec overlay in bin/fold/fold_spec.py.

The spec is in the design's chain lettering, the fold input is in positional
lettering, and the join between them is a sequence match. What these guard is
that a chain which does not match is left out loudly rather than mapped onto
whichever letter happened to be free - a glycan on the wrong protein folds and
scores perfectly well.
"""

import importlib.util
import sys
from pathlib import Path

import pytest

_SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "fold" / "fold_spec.py"


def _load():
    spec = importlib.util.spec_from_file_location("fold_spec", _SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["fold_spec"] = mod
    spec.loader.exec_module(mod)
    return mod


TARGET_1 = "MKNYTFRCLQMSSFANRCLQM"
TARGET_2 = "GGSAWETRQKLPDEFGHIKLM"
DESIGN_BINDER = "PPPEEELLLKKKAAAVVVWWW"
OTHER_BINDER = "QQQDDDIIIRRRTTTYYYNNN"


def _spec():
    """Design lettering: A and D targets, B the binder, E and F glycans."""
    return {
        "sequences": [
            {"protein": {"id": "A", "sequence": TARGET_1}},
            {"protein": {"id": "B", "sequence": DESIGN_BINDER}},
            {"protein": {"id": "D", "sequence": TARGET_2}},
            {"ligand": {"id": ["E", "F"], "ccdCodes": ["NAG", "NAG"]}},
        ],
        "bondedAtomPairs": [
            [["A", 3, "ND2"], ["E", 1, "C1"]],
            [["D", 10, "ND2"], ["F", 1, "C1"]],
            [["E", 1, "O4"], ["E", 2, "C1"]],
        ],
    }


def test_targets_map_by_sequence_and_the_spec_binder_drops_out():
    mod = _load()
    # The fold input is target_1, target_2, then this design's own binder.
    ov = mod.build_overlay(_spec(), [TARGET_1, TARGET_2, OTHER_BINDER])
    assert ov.chain_map["A"] == "A"
    assert ov.chain_map["D"] == "B"
    assert ov.unmatched_spec_chains == ["B"]
    assert ov.unmatched_run_chains == ["C"]


def test_the_glycans_take_the_ids_after_the_fasta_chains():
    mod = _load()
    ov = mod.build_overlay(_spec(), [TARGET_1, TARGET_2, OTHER_BINDER])
    assert [(e.chain_id, e.spec_chain_id, e.ccd_codes) for e in ov.entities] == [
        ("D", "E", ["NAG", "NAG"]),
        ("E", "F", ["NAG", "NAG"]),
    ]


def test_bonds_are_relabelled_without_renumbering():
    mod = _load()
    ov = mod.build_overlay(_spec(), [TARGET_1, TARGET_2, OTHER_BINDER])
    assert [
        (b.chain_id1, b.res1, b.atom1, b.chain_id2, b.res2, b.atom2) for b in ov.bonds
    ] == [
        ("A", 3, "ND2", "D", 1, "C1"),
        ("B", 10, "ND2", "E", 1, "C1"),
        ("D", 1, "O4", "D", 2, "C1"),
    ]


def test_a_chain_order_that_differs_from_the_spec_still_matches():
    mod = _load()
    # targets.fasta can list the targets in any order; the match is on sequence.
    ov = mod.build_overlay(_spec(), [TARGET_2, OTHER_BINDER, TARGET_1])
    assert ov.chain_map["D"] == "A"
    assert ov.chain_map["A"] == "C"
    bond = next(b for b in ov.bonds if b.atom1 == "ND2" and b.res1 == 3)
    assert bond.chain_id1 == "C"


def test_a_bond_on_a_dropped_chain_is_dropped_not_moved():
    mod = _load()
    spec = _spec()
    # A disulphide inside the spec design's own binder: no sibling design has it.
    spec["bondedAtomPairs"].append([["B", 2, "SG"], ["B", 9, "SG"]])
    ov = mod.build_overlay(spec, [TARGET_1, TARGET_2, OTHER_BINDER])
    assert ov.dropped_bonds == [[["B", 2, "SG"], ["B", 9, "SG"]]]
    assert all("B" not in (b.chain_id1, b.chain_id2) or b.res1 != 2 for b in ov.bonds)


def test_a_modified_residue_matches_its_parent_letter():
    mod = _load()
    # pdb_to_fasta reads SEP as S; the spec writes X plus a modification.
    spec = {
        "sequences": [
            {
                "protein": {
                    "id": "A",
                    "sequence": "MKNYTFRCLQMSSFANRCLQX",
                    "modifications": [{"ptmType": "SEP", "ptmPosition": 21}],
                }
            }
        ]
    }
    ov = mod.build_overlay(spec, [TARGET_1])
    assert ov.chain_map == {"A": "A"}
    assert ov.modifications == {"A": [(21, "SEP")]}


def test_a_nucleic_acid_target_chain_is_carried_rather_than_matched():
    mod = _load()
    # A DNA chain is a polymer, but not one a protein FASTA can hold. It is carried
    # like a glycan rather than matched against a FASTA record, and a protein binder
    # can then be refolded against a target that has one.
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": TARGET_1}},
            {"dna": {"id": ["B", "C"], "sequence": "GATTACA"}},
            {"ligand": {"id": "D", "ccdCodes": ["ZN"]}},
        ],
        "bondedAtomPairs": [[["B", 3, "N7"], ["D", 1, "ZN"]]],
    }
    ov = mod.build_overlay(spec, [TARGET_1, OTHER_BINDER])
    assert [(e.chain_id, e.kind, e.sequence or e.ccd_codes) for e in ov.entities] == [
        ("C", "dna", "GATTACA"),
        ("D", "dna", "GATTACA"),
        ("E", "ligand", ["ZN"]),
    ]
    assert ov.unmatched_spec_chains == []
    bond = ov.bonds[0]
    assert (bond.chain_id1, bond.res1, bond.chain_id2) == ("C", 3, "E")


def test_more_chains_than_letters_is_an_error():
    mod = _load()
    spec = {"sequences": [{"ligand": {"id": [str(i) for i in range(5)], "ccdCodes": ["NAG"]}}]}
    with pytest.raises(ValueError, match="more than the"):
        mod.build_overlay(spec, [TARGET_1] * 24)


def test_an_empty_spec_is_an_empty_overlay():
    mod = _load()
    ov = mod.build_overlay({"sequences": []}, [TARGET_1, OTHER_BINDER])
    assert not ov
    assert ov.unmatched_run_chains == ["A", "B"]
