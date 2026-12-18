"""The bond check in bin/refold/check_spec_bonds.py.

A bond in an AF3 spec carries a residue position and an atom name, and nothing in the
file makes them agree. The real failure this guards against: a target cropped to
residues 6-180 and written without `_entity_poly_seq` gave a 175-residue sequence whose
position 15 is label_seq_id 20, so the Asn-NAG bonds came out on an arginine.
"""

import importlib.util
import sys
from pathlib import Path

import pytest

pytest.importorskip("biotite", reason="the bond check reads the component dictionary")

_SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "refold" / "check_spec_bonds.py"


def _load():
    spec = importlib.util.spec_from_file_location("check_spec_bonds", _SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["check_spec_bonds"] = mod
    spec.loader.exec_module(mod)
    return mod


# Position 15 is the N the glycan belongs on; position 20 is a methionine, which is
# what a five-residue shift in the numbering would land on.
_SEQUENCE = "KNYTFRCLQMSSFAN" + "RCLQM"
_GLYCAN = {"ligand": {"id": "E", "ccdCodes": ["NAG", "NAG"]}}
_PROTEIN = {"protein": {"id": "A", "sequence": _SEQUENCE}}


def _spec(bonds):
    return {"sequences": [_PROTEIN, _GLYCAN], "bondedAtomPairs": bonds}


def test_a_bond_on_the_right_residue_passes():
    mod = _load()
    errors, _ = mod.check(_spec([[["A", 15, "ND2"], ["E", 1, "C1"]]]))
    assert errors == []


def test_a_bond_shifted_onto_another_residue_fails():
    mod = _load()
    errors, _ = mod.check(_spec([[["A", 20, "ND2"], ["E", 1, "C1"]]]))
    assert len(errors) == 1
    assert "MET does not have" in errors[0]


def test_a_position_past_the_end_of_the_chain_fails():
    mod = _load()
    errors, _ = mod.check(_spec([[["A", 999, "ND2"], ["E", 1, "C1"]]]))
    assert len(errors) == 1 and "outside the chain" in errors[0]


def test_a_bond_naming_a_chain_the_spec_has_no_entity_for_fails():
    mod = _load()
    errors, _ = mod.check(_spec([[["Z", 1, "ND2"], ["E", 1, "C1"]]]))
    assert len(errors) == 1 and "no entity" in errors[0]


def test_a_ligand_atom_is_checked_against_its_own_ccd_code():
    mod = _load()
    errors, _ = mod.check(_spec([[["A", 15, "ND2"], ["E", 2, "NOPE"]]]))
    assert len(errors) == 1 and "NAG does not have" in errors[0]


def test_an_unknown_residue_is_reported_rather_than_failed():
    mod = _load()
    spec = {
        "sequences": [{"protein": {"id": "A", "sequence": "AAXAA"}}, _GLYCAN],
        "bondedAtomPairs": [[["A", 3, "ND2"], ["E", 1, "C1"]]],
    }
    errors, notes = mod.check(spec)
    assert errors == []
    assert any("not checked" in n for n in notes)


def test_binder_chemistry_fails_strict_and_drops_detached_ligand_when_allowed(
    tmp_path: Path, monkeypatch
):
    import json

    mod = _load()
    spec_data = {
        "sequences": [
            {"protein": {"id": "A", "sequence": _SEQUENCE}},
            {
                "protein": {
                    "id": "B",
                    "sequence": _SEQUENCE,
                    "modifications": [{"ptmType": "SEP", "ptmPosition": 2}],
                }
            },
            {"ligand": {"id": "L", "ccdCodes": ["NAG"]}},
            {"ligand": {"id": "K", "ccdCodes": ["NAG"]}},
        ],
        "bondedAtomPairs": [
            [["B", 15, "ND2"], ["L", 1, "C1"]],
            [["A", 15, "ND2"], ["K", 1, "C1"]],
        ],
    }

    spec_strict = tmp_path / "strict_spec.json"
    spec_strict.write_text(json.dumps(spec_data))
    monkeypatch.setattr(
        "sys.argv",
        ["x", str(spec_strict), "--strip-binder-chemistry", "B", "--on-unsupported", "error"],
    )
    assert mod.main() == 1
    # Strict mode must not mutate the spec file.
    assert json.loads(spec_strict.read_text())["sequences"][1]["protein"].get("modifications")

    spec_drop = tmp_path / "drop_spec.json"
    spec_drop.write_text(json.dumps(spec_data))
    monkeypatch.setattr(
        "sys.argv",
        ["x", str(spec_drop), "--strip-binder-chemistry", "B", "--on-unsupported", "drop"],
    )
    assert mod.main() == 0
    cleaned = json.loads(spec_drop.read_text())
    chain_ids = [
        e["id"] for item in cleaned["sequences"] for e in item.values()
    ]
    # Ligand L was only attached to binder B so it is dropped; K remains attached to target A.
    assert "L" not in chain_ids
    assert "K" in chain_ids
    binder_ent = next(
        item["protein"] for item in cleaned["sequences"]
        if item.get("protein", {}).get("id") == "B"
    )
    assert "modifications" not in binder_ent
    assert cleaned["bondedAtomPairs"] == [[["A", 15, "ND2"], ["K", 1, "C1"]]]


def test_invalid_binder_bond_still_fails_before_stripping(tmp_path: Path, monkeypatch):
    import json

    mod = _load()
    spec_file = tmp_path / "bad_binder_bond.json"
    spec_file.write_text(json.dumps({
        "sequences": [
            {"protein": {"id": "A", "sequence": _SEQUENCE}},
            {"protein": {"id": "B", "sequence": _SEQUENCE}},
            _GLYCAN,
        ],
        "bondedAtomPairs": [[["B", 20, "ND2"], ["E", 1, "C1"]]],
    }))
    monkeypatch.setattr(
        "sys.argv",
        ["x", str(spec_file), "--strip-binder-chemistry", "B", "--on-unsupported", "drop"],
    )
    assert mod.main() == 1
