#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = ["pytest", "biopython"]
# ///

"""Tests for bin/inverse_fold/rfd4_to_fold_inputs.py.

    uv run --with pytest --with biopython pytest tests/bin/test_rfd4_to_fold_inputs.py -q
"""

import csv
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin" / "inverse_fold"))
import rfd4_to_fold_inputs as adapter  # noqa: E402

THREE = {
    "A": "ALA",
    "C": "CYS",
    "D": "ASP",
    "E": "GLU",
    "G": "GLY",
    "M": "MET",
    "W": "TRP",
}


def _write_pdb(path: Path, chains: "dict[str, str]") -> Path:
    """Minimal CA-only PDB, enough for Bio.PDB to read one sequence per chain."""
    lines = []
    serial = 1
    for chain_id, seq in chains.items():
        for index, letter in enumerate(seq, start=1):
            lines.append(
                f"ATOM  {serial:>5}  CA  {THREE[letter]} {chain_id}{index:>4}    "
                f"{index * 3.8:>8.3f}{0.0:>8.3f}{0.0:>8.3f}  1.00  0.00           C"
            )
            serial += 1
        lines.append("TER")
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _convert(tmp_path: Path, native, designs, **kwargs):
    native_path = _write_pdb(tmp_path / "complex.pdb", native)
    design_dir = tmp_path / "designs"
    design_dir.mkdir()
    for index, chains in enumerate(designs, start=1):
        _write_pdb(design_dir / f"complex_b0_{index}.pdb", chains)

    out = tmp_path / "out"
    kwargs.setdefault("design_chains", "B")
    return (
        adapter.convert(
            design_paths=adapter.collect_designs([str(design_dir)]),
            native_path=native_path,
            source_structure="complex",
            engine="rfd4_proteina",
            code="rfd4",
            variant="default",
            checkpoint="nvidia/RFD4-Proteina",
            complex_out_dir=out / "complex",
            binder_out_dir=out / "binders",
            target_fasta_out=out / "target.fasta",
            manifest_out=out / "manifest.json",
            scores_out=out / "scores.tsv",
            combined_fasta_out=out / "designs.fasta",
            **kwargs,
        ),
        out,
    )


def test_binder_mode_emits_fastas_manifest_and_scores(tmp_path: Path) -> None:
    manifest, out = _convert(
        tmp_path,
        native={"A": "MWDE", "B": "GGG"},
        designs=[{"A": "MWDE", "B": "AAA"}, {"A": "MWDE", "B": "DDD"}],
    )

    assert manifest["refold_mode"] == "binder"
    assert manifest["binder_chain"] == "B"
    assert manifest["target_chain"] == "A"
    # The fixed chain's sequence is what downstream folds as the target.
    assert manifest["target"] == {"id": "target", "seq": "MWDE"}
    assert (out / "target.fasta").read_text() == ">target\nMWDE\n"

    assert sorted(manifest["designs"]) == [
        "complex__rfd4-default__1",
        "complex__rfd4-default__2",
    ]
    first = manifest["designs"]["complex__rfd4-default__1"]
    assert first["n_chains"] == 2
    assert first["seq"] == "AAA"
    assert first["is_native"] is False

    # Binder mode writes the binder chain alone as well as the whole complex.
    assert (out / "binders" / "complex__rfd4-default__1.fasta").read_text() == (
        ">complex__rfd4-default__1\nAAA\n"
    )
    assert (out / "complex" / "complex__rfd4-default__1.fasta").read_text() == (
        ">complex__rfd4-default__1_A\nMWDE\n>complex__rfd4-default__1_B\nAAA\n"
    )

    rows = list(csv.DictReader((out / "scores.tsv").open(), delimiter="\t"))
    assert [r["design_id"] for r in rows] == [
        "complex__rfd4-default__1",
        "complex__rfd4-default__2",
    ]
    assert rows[0]["engine"] == "rfd4_proteina"
    assert rows[0]["variant"] == "default"
    assert rows[0]["checkpoint"] == "nvidia/RFD4-Proteina"
    assert rows[0]["chains"] == "A,B"
    assert rows[0]["chain_lengths"] == "4,3"
    assert rows[0]["sequence"] == "MWDE/AAA"
    assert rows[0]["rfd4_design_cif"] == "complex_b0_1.pdb"

    # RFD4-Proteina emits structures, so this is the only sequence file the engine's
    # publish directory gets.
    assert (out / "designs.fasta").read_text() == (
        ">complex__rfd4-default__1\nMWDE/AAA\n"
        ">complex__rfd4-default__2\nMWDE/DDD\n"
    )


def test_native_control_is_unattributed(tmp_path: Path) -> None:
    manifest, out = _convert(
        tmp_path,
        native={"A": "MWDE", "B": "GGG"},
        designs=[{"A": "MWDE", "B": "AAA"}],
        include_native=True,
    )
    assert manifest["designs"]["complex__native"]["is_native"] is True
    rows = {r["design_id"]: r for r in csv.DictReader((out / "scores.tsv").open(), delimiter="\t")}
    native_row = rows["complex__native"]
    assert native_row["engine"] == ""
    assert native_row["variant"] == "native"
    assert native_row["checkpoint"] == ""
    assert native_row["rfd4_design_cif"] == ""
    assert native_row["sequence"] == "MWDE/GGG"


def test_all_chains_designed_is_whole_structure_mode(tmp_path: Path) -> None:
    manifest, out = _convert(
        tmp_path,
        native={"A": "MWDE", "B": "GGG"},
        designs=[{"A": "DDDD", "B": "AAA"}],
        design_chains="",
    )
    assert manifest["refold_mode"] == "whole"
    assert manifest["target"] is None
    assert not (out / "binders").exists()
    assert manifest["designs"]["complex__rfd4-default__1"]["seq"] == "DDDD/AAA"


def test_changed_fixed_chain_fails_the_task(tmp_path: Path) -> None:
    # C_SEQ is a model condition rather than a hard constraint, so a target chain that
    # came back redesigned has to stop the run: every downstream RMSD and DockQ number
    # would otherwise be measured against a complex that is not the input.
    with pytest.raises(ValueError, match="changed chain A, which was held fixed"):
        _convert(
            tmp_path,
            native={"A": "MWDE", "B": "GGG"},
            designs=[{"A": "MWDC", "B": "AAA"}],
        )


def test_unknown_design_chain_is_rejected(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="not present in"):
        _convert(
            tmp_path,
            native={"A": "MWDE", "B": "GGG"},
            designs=[{"A": "MWDE", "B": "AAA"}],
            design_chains="Z",
        )


def test_chain_set_mismatch_is_rejected(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="RFD4-Proteina renamed or dropped a chain"):
        _convert(
            tmp_path,
            native={"A": "MWDE", "B": "GGG"},
            designs=[{"A": "MWDE"}],
        )
