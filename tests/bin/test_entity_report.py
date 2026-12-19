#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = ["pytest"]
# ///

"""Tests for bin/fold/entity_report.py."""

import importlib.util
import json
from pathlib import Path


def _load():
    spec = importlib.util.spec_from_file_location(
        "entity_report",
        Path(__file__).resolve().parents[2] / "bin" / "fold" / "entity_report.py",
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_protein_only_when_no_spec():
    mod = _load()
    rows = mod.build_entity_report(["af2", "boltz", "af3"], spec_path=None)
    assert [(r["engine"], r["status"]) for r in rows] == [
        ("af2", "protein_only"),
        ("boltz", "protein_only"),
        ("af3", "protein_only"),
    ]


def test_openfold3_reports_only_the_omitted_bonds(tmp_path: Path):
    spec_path = tmp_path / "spec.json"
    spec_path.write_text(json.dumps({
        "sequences": [
            {"dna": {"id": "Q", "sequence": "AT"}},
            {"rna": {"id": "R", "sequence": "AU"}},
        ],
        "bondedAtomPairs": [
            [["Q", 1, "O3'"], ["Q", 2, "P"]],
            [["R", 1, "O3'"], ["Q", 1, "P"]],
        ],
    }))
    row, = _load().build_entity_report(["openfold3"], spec_path)
    assert row["status"] == "partial"
    assert row["dropped_chains"] == ""
    assert row["dropped_features"] == "nucleic_acid_bonds"


def test_per_engine_drops_and_notes(tmp_path: Path):
    mod = _load()
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": "ACDEF", "modifications": [{"ptmType": "SEP", "ptmPosition": 2}]}},
            {"dna": {"id": "C", "sequence": "ATCG"}},
            {"ligand": {"id": "E", "ccdCodes": ["NAG", "NAG"]}},
            {"ligand": {"id": "L", "ccdCodes": ["ZN"]}},
            {"ligand": {"id": "S", "smiles": "CCO"}},
        ],
        "bondedAtomPairs": [
            [["A", 1, "ND2"], ["E", 1, "C1"]],
            [["A", 2, "SG"], ["A", 5, "SG"]],
            [["A", 3, "ND2"], ["S", 1, "C1"]],
        ],
    }
    spec_path = tmp_path / "spec.json"
    spec_path.write_text(json.dumps(spec))
    chai_dropped = tmp_path / "chai_dropped_chains.txt"
    chai_dropped.write_text("S\nA:2-5\n")

    methods = ["af2", "af2_mono", "openfold3", "chai1", "boltz", "protenix", "rf3", "af3", "esmfold2", "esmfold2_fast"]
    rows = {r["engine"]: r for r in mod.build_entity_report(methods, spec_path, [chai_dropped])}

    assert rows["af2"]["status"] == "partial"
    assert rows["af2"]["dropped_chains"] == "C,E,L,S"
    assert rows["af2"]["dropped_features"] == "PTMs,bonds"
    assert rows["af2_mono"]["status"] == "partial"

    assert rows["openfold3"]["status"] == "partial"
    assert set(rows["openfold3"]["dropped_chains"].split(",")) == {"E", "S"}
    assert "covalent_ligand_bonds" in rows["openfold3"]["dropped_features"]
    assert "polymer_bonds" in rows["openfold3"]["dropped_features"]

    assert rows["chai1"]["status"] == "partial"
    assert rows["chai1"]["dropped_chains"] == "S"
    assert rows["chai1"]["dropped_features"] == "A:2-5"
    assert "SMILES" in rows["chai1"]["notes"]

    for eng in ("boltz", "protenix", "rf3"):
        assert rows[eng]["status"] == "partial"
        assert rows[eng]["dropped_features"] == "smiles_bonds"
    assert "split into per-residue" in rows["rf3"]["notes"]

    for eng in ("af3", "esmfold2", "esmfold2_fast"):
        assert rows[eng]["status"] == "full"
        assert rows[eng]["dropped_chains"] == ""
        assert rows[eng]["dropped_features"] == ""
