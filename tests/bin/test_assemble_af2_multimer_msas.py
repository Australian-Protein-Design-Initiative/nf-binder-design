#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = ["pytest"]
# ///

"""Tests for bin/fold/assemble_af2_multimer_msas.py (stdlib; no AF2 container)."""

import sys
import importlib.util
from pathlib import Path
from typing import List
from unittest import mock

_MODPATH = Path(__file__).resolve().parents[2] / "bin" / "fold" / "assemble_af2_multimer_msas.py"
_spec = importlib.util.spec_from_file_location("assemble_af2_multimer_msas", _MODPATH)
asm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(asm)


def test_a3m_to_stockholm_uniquifies_duplicate_ids() -> None:
    records = [
        ("101", "ACDE"),
        ("hitA", "AC-E"),
        ("101", "A-DE"),
        ("hitA extra", "ACDE"),
    ]
    sto = asm.a3m_to_stockholm(records)
    names = [
        line.split()[0]
        for line in sto.splitlines()
        if line and not line.startswith(("#", "//"))
    ]
    assert names == ["101", "hitA", "101_2", "hitA_2"]
    assert len(names) == len(set(names))


def _write_pair(tmp_path: Path, n_targets: int) -> Path:
    lines = []
    for i in range(n_targets):
        lines += [f">tgt{i}", "ACDEFGHIKL"]
    lines += [">binder", "MNPQRS"]
    pair = tmp_path / "pair.fasta"
    pair.write_text("\n".join(lines) + "\n")
    return pair


def _write_a3m(tmp_path: Path, name: str) -> Path:
    a3m = tmp_path / name
    a3m.write_text(">query\nACDEFGHIKL\n>hit1\nACDEfgHIKL\n")
    return a3m


def _run(argv: List[object]) -> int:
    with mock.patch.object(sys, "argv", ["assemble"] + [str(a) for a in argv]):
        return asm.main()


def _is_query_only(chain_dir: Path) -> bool:
    return chain_dir.joinpath("bfd_uniref_hits.a3m").read_text().count(">") == 1


def test_two_records_target_from_a3m_binder_query_only(tmp_path: Path) -> None:
    pair = _write_pair(tmp_path, 1)
    a3m = _write_a3m(tmp_path, "t0.a3m")
    assert _run(["--pair-fasta", pair, "--pair-id", "P", "--target-a3ms", a3m, "-o", tmp_path]) == 0

    msas = tmp_path / "P" / "msas"
    assert sorted(d.name for d in msas.iterdir()) == ["A", "B"]
    assert not _is_query_only(msas / "A")
    assert _is_query_only(msas / "B")
    for chain in ("A", "B"):
        assert (msas / chain / "uniprot_hits.sto").is_file()


def test_four_records_three_targets_then_binder(tmp_path: Path) -> None:
    pair = _write_pair(tmp_path, 3)
    a3ms = [_write_a3m(tmp_path, f"t{i}.a3m") for i in range(3)]
    assert _run(["--pair-fasta", pair, "--pair-id", "P", "--target-a3ms", *a3ms, "-o", tmp_path]) == 0

    msas = tmp_path / "P" / "msas"
    assert sorted(d.name for d in msas.iterdir()) == ["A", "B", "C", "D"]
    for chain in ("A", "B", "C"):
        assert not _is_query_only(msas / chain)
        assert (msas / chain / "uniprot_hits.sto").is_file()
    assert _is_query_only(msas / "D")


def test_single_dummy_entry_means_no_msas(tmp_path: Path) -> None:
    pair = _write_pair(tmp_path, 3)
    dummy = tmp_path / "empty"
    dummy.touch()
    assert _run(["--pair-fasta", pair, "--pair-id", "P", "--target-a3ms", dummy, "-o", tmp_path]) == 0
    msas = tmp_path / "P" / "msas"
    assert all(_is_query_only(msas / c) for c in ("A", "B", "C", "D"))


def test_msa_count_mismatch_is_an_error(tmp_path: Path) -> None:
    pair = _write_pair(tmp_path, 3)
    a3ms = [_write_a3m(tmp_path, f"t{i}.a3m") for i in range(2)]
    assert _run(["--pair-fasta", pair, "--pair-id", "P", "--target-a3ms", *a3ms, "-o", tmp_path]) == 1


def test_multichain_binder_with_n_targets_makes_all_binder_chains_query_only(tmp_path: Path) -> None:
    pair = tmp_path / "pair_2b.fasta"
    pair.write_text(">t0\nACDEFGHIKL\n>b0\nMKTAYIAKQR\n>b1\nGGGGSSSSAA\n")
    a3m = tmp_path / "t0.a3m"
    a3m.write_text("#10\t1\n>query\nACDEFGHIKL\n>hit1\nACDEfgHIKL\n")
    assert _run([
        "--pair-fasta", pair, "--pair-id", "P", "--target-a3ms", a3m, "--n-targets", "1", "-o", tmp_path
    ]) == 0
    msas = tmp_path / "P" / "msas"
    assert sorted(d.name for d in msas.iterdir()) == ["A", "B", "C"]
    assert not _is_query_only(msas / "A")
    assert "#" not in (msas / "A" / "bfd_uniref_hits.a3m").read_text()
    assert _is_query_only(msas / "B")
    assert _is_query_only(msas / "C")
