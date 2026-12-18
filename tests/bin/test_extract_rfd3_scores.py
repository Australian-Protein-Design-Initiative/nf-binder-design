#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = ["pytest"]
# ///

"""Tests for bin/rfd3/extract_rfd3_scores.py multi-chain target/binder reductions."""

import importlib.util
import json
from pathlib import Path

_MODPATH = Path(__file__).resolve().parents[2] / "bin" / "rfd3" / "extract_rfd3_scores.py"
_spec = importlib.util.spec_from_file_location("extract_rfd3_scores", _MODPATH)
ers = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ers)


def _symmetric_matrix():
    # A=0, B=1 (targets); C=2, D=3 (binders)
    # AB=1, AC=7, AD=5, BC=8, BD=3, CD=2 -> cross-boundary min is BD=3.
    return [
        [0.0, 1.0, 7.0, 5.0],
        [1.0, 0.0, 8.0, 3.0],
        [7.0, 8.0, 0.0, 2.0],
        [5.0, 3.0, 2.0, 0.0],
    ]


def test_rf3_multichain_plain_and_suffixed_ids(tmp_path: Path) -> None:
    mat = _symmetric_matrix()
    for label, cids in (("plain", ["A", "B", "C", "D"]), ("suffixed", ["A_1", "B_1", "C_1", "D_1"])):
        p = tmp_path / f"{label}_summary_confidences.json"
        p.write_text(json.dumps({
            "chain_ids": cids,
            "chain_ptm": [0.8, 0.6, 0.9, 0.7],
            "chain_pair_pae_min": mat,
        }))
        row = ers.extract_rf3(p, target_chain="A,B", binder_chain="C,D")
        assert row["pair_pae_min"] == 3.0, label
        assert abs(row["plddt_target"] - 0.7) < 1e-6, label
        assert abs(row["plddt_binder"] - 0.8) < 1e-6, label


def test_rf3_multichain_missing_chain_ids_returns_none_not_target_target(tmp_path: Path) -> None:
    p = tmp_path / "no_ids_summary_confidences.json"
    p.write_text(json.dumps({
        "chain_ptm": [0.8, 0.6, 0.9, 0.7],
        "chain_pair_pae_min": _symmetric_matrix(),
    }))
    row = ers.extract_rf3(p, target_chain="A,B", binder_chain="C,D")
    assert row["pair_pae_min"] is None
    assert row["plddt_target"] is None
    assert row["plddt_binder"] is None


def test_rf3_multichain_uses_sibling_full_confidences_token_chain_ids(tmp_path: Path) -> None:
    p = tmp_path / "design_summary_confidences.json"
    full = tmp_path / "design_confidences.json"
    p.write_text(json.dumps({
        "chain_ptm": [0.8, 0.6, 0.9, 0.7],
        "chain_pair_pae_min": _symmetric_matrix(),
    }))
    full.write_text(json.dumps({"token_chain_ids": ["A_1", "A_1", "B_1", "C_1", "D_1"]}))
    row = ers.extract_rf3(p, target_chain="A,B", binder_chain="C,D")
    assert row["pair_pae_min"] == 3.0


def test_rf3_second_binder_only_contact(tmp_path: Path) -> None:
    # Only binder D (index 3) contacts target B (index 1); binder C has high PAE everywhere.
    mat = [
        [0.0, 1.0, 28.0, 25.0],
        [1.0, 0.0, 29.0, 2.5],
        [28.0, 29.0, 0.0, 4.0],
        [25.0, 2.5, 4.0, 0.0],
    ]
    p = tmp_path / "second_binder_summary_confidences.json"
    p.write_text(json.dumps({
        "chain_ids": ["A_1", "B_1", "C_1", "D_1"],
        "chain_ptm": [0.8, 0.8, 0.5, 0.9],
        "chain_pair_pae_min": mat,
    }))
    row = ers.extract_rf3(p, target_chain="A,B", binder_chain="C,D")
    assert row["pair_pae_min"] == 2.5


def test_rf3_multichain_sorted_axis_with_permuted_token_chain_ids(tmp_path: Path) -> None:
    # Foundry 0.2.0 indexes chain matrices by sorted unique chain IDs regardless of
    # token appearance order (e.g. binder tokens before target tokens).
    for label, token_order in (
        ("binder_between", ["C_1", "A_1", "B_1", "D_1"]),
        ("binders_first", ["C_1", "D_1", "A_1", "B_1"]),
    ):
        sub = tmp_path / label
        sub.mkdir()
        p = sub / "design_summary_confidences.json"
        full = sub / "design_confidences.json"
        p.write_text(json.dumps({
            "chain_ptm": [0.8, 0.6, 0.9, 0.7],
            "chain_pair_pae_min": _symmetric_matrix(),
        }))
        full.write_text(json.dumps({"token_chain_ids": token_order}))
        row = ers.extract_rf3(p, target_chain="A,B", binder_chain="C,D")
        assert row["pair_pae_min"] == 3.0, label
        assert abs(row["plddt_target"] - 0.7) < 1e-6, label
        assert abs(row["plddt_binder"] - 0.8) < 1e-6, label


def test_rf3_incomplete_role_mapping_returns_none(tmp_path: Path) -> None:
    p = tmp_path / "incomplete_summary_confidences.json"
    p.write_text(json.dumps({
        "chain_ids": ["A", "B", "C", "D"],
        "chain_ptm": [0.8, 0.6, 0.9, 0.7],
        "chain_pair_pae_min": _symmetric_matrix(),
    }))
    row = ers.extract_rf3(p, target_chain="A,Z", binder_chain="C,D")
    assert row["pair_pae_min"] is None
    assert row["plddt_target"] is None
    assert row["plddt_binder"] is None
