#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = ["pytest"]
# ///

"""Tests for bin/rfd4_proteina/rfd4_config.py (stdlib; no RFD4-Proteina container)."""

import importlib.util
import json
from pathlib import Path

import pytest

_MODPATH = Path(__file__).resolve().parents[2] / "bin" / "rfd4_proteina" / "rfd4_config.py"
_spec = importlib.util.spec_from_file_location("rfd4_config", _MODPATH)
rfd4 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rfd4)


@pytest.mark.parametrize(
    "contig,expected",
    [
        ("50-120, /0, A17-131", ("A", "B")),
        ("A17-131, /0, 50-120", ("A", "B")),
        ("50-120,/0,A17-131", ("A", "B")),
        ("C17-131, /0, 50-120", ("C", "A")),
        ("A1-10, /0, B1-10, /0, 30-40", ("A", "C")),
        # A trailing P/R/D sets the chain type of an expandable segment
        ("20-30P, /0, A5-50", ("A", "B")),
    ],
)
def test_infer_chains(contig, expected) -> None:
    assert rfd4.infer_chains(contig) == expected


def test_infer_chains_named_expandable_joins_its_run() -> None:
    # E1 shares a run with B1-10, so it lands on chain B and there is no designed chain left
    with pytest.raises(SystemExit, match="no designed chain"):
        rfd4.infer_chains("A1-10, /0, E1:1-20, B1-10")


def test_infer_chains_requires_a_preserved_segment() -> None:
    with pytest.raises(SystemExit, match="no preserved segment"):
        rfd4.infer_chains("50-120, /0, 30-40")


def test_target_chain_ids_deduplicates_in_order() -> None:
    assert rfd4.target_chain_ids("B1-5, A1-10, /0, 50-60, /0, A20-30") == ["B", "A"]


def test_parse_hotspots() -> None:
    assert rfd4.parse_hotspots("A56, A115,B7") == [
        "sel('A/*/56')",
        "sel('A/*/115')",
        "sel('B/*/7')",
    ]


def test_parse_hotspots_rejects_a_bare_number() -> None:
    with pytest.raises(SystemExit, match="Could not parse hotspot"):
        rfd4.parse_hotspots("56")


def test_generate_spec_uses_the_default_binder_recipe(tmp_path: Path) -> None:
    out = tmp_path / "spec.json"
    rfd4.generate_spec("pdl1", "/elsewhere/PDL1.cif", "50-120, /0, A17-131", "A56", str(out))
    spec = json.loads(out.read_text())

    assert list(spec) == ["pdl1"]
    design = spec["pdl1"]
    # The input is referenced by basename, so the spec works against Nextflow-staged files
    assert design["input"] == "PDL1.cif"
    assert design["contig"] == "BINDER:50-120, /0, A17-131"
    assert design["conditions"]["C_CRDGRP"] == {"1": [{"select": "sel('A/*/*/[N,CA,C,O]')"}]}
    assert design["conditions"]["C_SEQ"] == {"true": [{"select": "sel('A')"}]}
    assert design["conditions"]["C_HOT"] == {"true": [{"select": "sel('A/*/56')"}]}
    assert design["conditions"]["C_SEQ_PROB_CYS"] == {"0.0": [{"select": "sel('*/BINDER')"}]}


@pytest.mark.parametrize(
    "contig,expected",
    [
        ("50-120, /0, A17-131", "BINDER:50-120, /0, A17-131"),
        ("A17-131, /0, 50-120", "A17-131, /0, BINDER:50-120"),
        # Already named, so the name is kept and only its spacing is normalised
        ("MYBINDER:50-120, /0, A17-131", "MYBINDER:50-120, /0, A17-131"),
        ("BINDER: 50-120, /0, A17-131", "BINDER:50-120, /0, A17-131"),
        ("A17-131, /0, BINDER : 50-120", "A17-131, /0, BINDER:50-120"),
        # Ambiguous: two designed runs
        ("50-120, /0, A17-131, /0, 30-40", "50-120, /0, A17-131, /0, 30-40"),
        # Ambiguous: the designed run has more than one segment
        ("A1-10, /0, 20-30, 5-10", "A1-10, /0, 20-30, 5-10"),
    ],
)
def test_name_binder_segments(contig, expected) -> None:
    assert rfd4.name_binder_segments(contig) == expected


def test_generate_spec_accepts_a_contig_that_names_the_binder(tmp_path: Path) -> None:
    out = tmp_path / "spec.json"
    rfd4.generate_spec("d", "t.cif", "BINDER: 50-120, /0, A17-131", None, str(out))
    design = json.loads(out.read_text())["d"]
    assert design["contig"] == "BINDER:50-120, /0, A17-131"
    assert design["conditions"]["C_SEQ_PROB_CYS"] == {"0.0": [{"select": "sel('*/BINDER')"}]}


def test_generate_spec_excludes_cys_from_a_custom_binder_name(tmp_path: Path) -> None:
    out = tmp_path / "spec.json"
    rfd4.generate_spec("d", "t.cif", "MYBINDER:50-120, /0, A17-131", None, str(out))
    conditions = json.loads(out.read_text())["d"]["conditions"]
    assert conditions["C_SEQ_PROB_CYS"] == {"0.0": [{"select": "sel('*/MYBINDER')"}]}


def test_generate_spec_leaves_an_ambiguous_contig_unnamed(tmp_path: Path) -> None:
    out = tmp_path / "spec.json"
    rfd4.generate_spec("d", "t.cif", "A1-10, /0, 20-30, 5-10", None, str(out))
    design = json.loads(out.read_text())["d"]
    assert design["contig"] == "A1-10, /0, 20-30, 5-10"
    assert "C_SEQ_PROB_CYS" not in design["conditions"]


def test_generate_spec_omits_hotspots_when_none_given(tmp_path: Path) -> None:
    out = tmp_path / "spec.json"
    rfd4.generate_spec("d", "t.cif", "50-120, /0, A17-131", None, str(out))
    assert "C_HOT" not in json.loads(out.read_text())["d"]["conditions"]


def test_generate_spec_preserves_annotations_for_partial_diffusion(tmp_path: Path) -> None:
    out = tmp_path / "spec.json"
    rfd4.generate_spec("d", "t.cif", "50-120, /0, A17-131", None, str(out), 0.3)
    assert json.loads(out.read_text())["d"]["input_as_annotated_cif"] is True


def _write_spec(tmp_path: Path, spec: dict) -> Path:
    path = tmp_path / "spec.json"
    path.write_text(json.dumps(spec))
    return path


def test_parse_inputs_resolves_relative_to_the_spec(tmp_path: Path) -> None:
    (tmp_path / "inputs").mkdir()
    path = _write_spec(tmp_path, {"d": {"input": "inputs/target.cif"}})
    assert rfd4.parse_inputs(str(path), None) == [str(tmp_path / "inputs" / "target.cif")]


def test_parse_inputs_covers_global_args_lists_and_duplicates(tmp_path: Path) -> None:
    path = _write_spec(
        tmp_path,
        {
            "global_args": {"input": "shared.cif"},
            "d1": {"input": ["a.cif", "b.cif"]},
            "d2": {"input": "a.cif"},
        },
    )
    names = [Path(p).name for p in rfd4.parse_inputs(str(path), None)]
    assert names == ["shared.cif", "a.cif", "b.cif"]


def test_parse_inputs_keeps_absolute_paths(tmp_path: Path) -> None:
    path = _write_spec(tmp_path, {"d": {"input": "/abs/target.cif"}})
    assert rfd4.parse_inputs(str(path), None) == ["/abs/target.cif"]


def test_stage_rewrites_every_input_to_a_basename(tmp_path: Path) -> None:
    path = _write_spec(
        tmp_path,
        {
            "global_args": {"input": "dir/shared.cif"},
            "d1": {"input": ["x/a.cif", "y/b.cif"], "contig": "50-60, /0, A1-10"},
        },
    )
    out = tmp_path / "staged.json"
    rfd4.stage_spec(str(path), str(out))
    staged = json.loads(out.read_text())

    assert staged["global_args"]["input"] == "shared.cif"
    assert staged["d1"]["input"] == ["a.cif", "b.cif"]
    # Everything else is carried through untouched
    assert staged["d1"]["contig"] == "50-60, /0, A1-10"


def test_inverse_fold_spec_pins_the_chains_that_are_not_designed(tmp_path: Path) -> None:
    out = tmp_path / "spec.json"
    rfd4.inverse_fold_spec("design", "/abs/path/complex.cif", "B", True, str(out))
    spec = json.loads(out.read_text())["design"]

    assert spec["input"] == "complex.cif"
    # No contig: the whole input is kept as it is, chain ids and numbering included.
    assert "contig" not in spec
    assert spec["conditions"]["C_SEQ"] == {"true": [{"select": "not sel('B')"}]}
    assert spec["conditions"]["C_SEQ_PROB_CYS"] == {"0.0": [{"select": "sel('B')"}]}


def test_inverse_fold_spec_with_every_chain_designed_has_no_c_seq(tmp_path: Path) -> None:
    out = tmp_path / "spec.json"
    rfd4.inverse_fold_spec("design", "complex.cif", "", True, str(out))
    conditions = json.loads(out.read_text())["design"]["conditions"]

    assert "C_SEQ" not in conditions
    assert conditions["C_SEQ_PROB_CYS"] == {"0.0": [{"select": "sel('*')"}]}


def test_inverse_fold_spec_without_conditions_is_just_the_input(tmp_path: Path) -> None:
    out = tmp_path / "spec.json"
    rfd4.inverse_fold_spec("design", "complex.cif", "", False, str(out))

    assert json.loads(out.read_text()) == {"design": {"input": "complex.cif"}}


def test_inverse_fold_spec_pins_several_chains(tmp_path: Path) -> None:
    out = tmp_path / "spec.json"
    rfd4.inverse_fold_spec("design", "complex.cif", "B, C", False, str(out))
    conditions = json.loads(out.read_text())["design"]["conditions"]

    assert conditions["C_SEQ"] == {"true": [{"select": "not sel('B') and not sel('C')"}]}


def test_inverse_fold_spec_is_stageable(tmp_path: Path) -> None:
    # RFD4_INVERSE_FOLD stages the spec next to the structure, so paths must survive it.
    spec_path = tmp_path / "spec.json"
    rfd4.inverse_fold_spec("design", "/abs/path/complex.cif", "B", True, str(spec_path))
    staged = tmp_path / "staged.json"
    rfd4.stage_spec(str(spec_path), str(staged))

    assert json.loads(staged.read_text())["design"]["input"] == "complex.cif"
