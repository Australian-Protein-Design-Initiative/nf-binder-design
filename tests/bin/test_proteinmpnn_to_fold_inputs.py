import csv
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin" / "inverse_fold"))
import proteinmpnn_to_fold_inputs as adapter


def _write_specs(path: Path, designable_entries: list[dict]) -> Path:
    specs = {
        "sequence": {"H": "ACDEF", "L": "GHIKL"},
        "designable": designable_entries,
        "symmetric": [],
    }
    path.write_text(json.dumps(specs), encoding="utf-8")
    return path


def test_binder_mode_non_ab_chains_and_native(tmp_path: Path) -> None:
    fasta = tmp_path / "ab.fasta"
    fasta.write_text(
        ">ab, score=2.1000, fixed_chains=[], designed_chains=['H', 'L'], model_name=v_48_020\n"
        "ACDEF/GHIKL\n"
        ">T=0.1, sample=0, score=1.2000, seq_recovery=0.4000\n"
        "MMMMM/GHIKL\n"
        ">T=0.2, sample=0, score=1.3500, seq_recovery=0.2000\n"
        "NNNNN/GHIKL\n",
        encoding="utf-8",
    )
    specs = _write_specs(
        tmp_path / "ab_res_specs.json",
        [{"chain": "H", "resid": i, "WTAA": "A", "MutTo": "all"} for i in range(1, 6)],
    )

    manifest = adapter.convert(
        fasta_path=fasta,
        res_specs_path=specs,
        source_structure="ab",
        engine="proteinmpnn",
        code="pmpnn",
        variant="hyper020",
        checkpoint="/weights/HyperMPNN/v48_020_epoch300_hyper.pt",
        complex_out_dir=tmp_path / "complex",
        binder_out_dir=tmp_path / "binders",
        target_fasta_out=tmp_path / "target.fasta",
        manifest_out=tmp_path / "manifest.json",
        scores_out=tmp_path / "ab__pmpnn-hyper020.tsv",
        target_id="antigen",
        include_native=True,
    )

    assert manifest["refold_mode"] == "binder"
    assert manifest["binder_chain"] == "H"
    assert manifest["target_chain"] == "L"
    assert manifest["target"] == {"id": "antigen", "seq": "GHIKL"}
    assert (tmp_path / "target.fasta").read_text(encoding="utf-8") == ">antigen\nGHIKL\n"

    # Single-chain binder FASTAs + whole-complex FASTAs emitted for native + 2 designs
    assert (tmp_path / "binders" / "ab__native.fasta").read_text(encoding="utf-8") == ">ab__native\nACDEF\n"
    assert (tmp_path / "binders" / "ab__pmpnn-hyper020__1.fasta").read_text(encoding="utf-8") == ">ab__pmpnn-hyper020__1\nMMMMM\n"
    assert (tmp_path / "complex" / "ab__pmpnn-hyper020__2.fasta").read_text(encoding="utf-8") == (
        ">ab__pmpnn-hyper020__2_H\nNNNNN\n>ab__pmpnn-hyper020__2_L\nGHIKL\n"
    )
    assert manifest["designs"]["ab__native"]["is_native"] is True
    assert manifest["designs"]["ab__pmpnn-hyper020__1"]["is_native"] is False
    assert manifest["designs"]["ab__pmpnn-hyper020__1"]["seq"] == "MMMMM"
    assert manifest["designs"]["ab__pmpnn-hyper020__1"]["n_chains"] == 2

    with (tmp_path / "ab__pmpnn-hyper020.tsv").open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert [r["design_id"] for r in rows] == [
        "ab__native",
        "ab__pmpnn-hyper020__1",
        "ab__pmpnn-hyper020__2",
    ]
    # The native control is emitted once per structure by whichever variant is first,
    # so it must not be filed under that variant: its engine/variant/checkpoint and
    # every pmpnn_* column stay blank, with variant marked 'native'.
    assert rows[0]["sample"] == "native"
    assert rows[0]["variant"] == "native"
    assert rows[0]["engine"] == ""
    assert rows[0]["checkpoint"] == ""
    assert all(rows[0][c] == "" for c in adapter.PMPNN_COLUMNS)
    # The shared columns that describe the structure itself are still filled in.
    assert rows[0]["source_structure"] == "ab"
    assert rows[0]["binder_chain"] == "H"
    assert rows[0]["sequence"] == "ACDEF/GHIKL"
    assert rows[1]["checkpoint"] == "/weights/HyperMPNN/v48_020_epoch300_hyper.pt"
    assert rows[1]["pmpnn_model_name"] == "v_48_020"
    assert rows[2]["pmpnn_temperature"] == "0.2"


def test_three_chain_complex_falls_back_to_whole_mode(tmp_path: Path) -> None:
    fasta = tmp_path / "tri.fasta"
    fasta.write_text(
        ">tri, score=1.0, fixed_chains=[], designed_chains=['A', 'B', 'C'], model_name=v_48_020\n"
        "AAA/BBB/CCC\n"
        ">T=0.1, sample=0, score=0.9, seq_recovery=0.5\n"
        "AAA/BBB/DDD\n",
        encoding="utf-8",
    )
    specs = _write_specs(
        tmp_path / "tri_res_specs.json",
        [{"chain": "C", "resid": 1, "WTAA": "C", "MutTo": "all"}],
    )
    manifest = adapter.convert(
        fasta_path=fasta,
        res_specs_path=specs,
        source_structure="tri",
        engine="proteinmpnn",
        code="pmpnn",
        variant="v48020",
        checkpoint="/weights/ProteinMPNN/v_48_020.pt",
        complex_out_dir=tmp_path / "complex",
        binder_out_dir=tmp_path / "binders",
        target_fasta_out=tmp_path / "target.fasta",
        manifest_out=tmp_path / "manifest.json",
        scores_out=tmp_path / "tri.tsv",
    )
    assert manifest["refold_mode"] == "whole"
    assert manifest["target"] is None
    assert not (tmp_path / "target.fasta").exists()
    assert not (tmp_path / "binders").exists()
    assert (tmp_path / "complex" / "tri__pmpnn-v48020__1.fasta").exists()


def test_zero_design_records_fails(tmp_path: Path) -> None:
    fasta = tmp_path / "empty.fasta"
    fasta.write_text(
        ">empty, score=1.0, fixed_chains=[], designed_chains=['A'], model_name=v_48_020\n"
        "ACDEF\n",
        encoding="utf-8",
    )
    specs = _write_specs(
        tmp_path / "specs.json",
        [{"chain": "A", "resid": 1, "WTAA": "A", "MutTo": "all"}],
    )
    with pytest.raises(ValueError, match="0 designed sequences"):
        adapter.convert(
            fasta_path=fasta,
            res_specs_path=specs,
            source_structure="empty",
            engine="proteinmpnn",
            code="pmpnn",
            variant="v48020",
            checkpoint="/weights/ProteinMPNN/v_48_020.pt",
            complex_out_dir=tmp_path / "complex",
            binder_out_dir=tmp_path / "binders",
            target_fasta_out=tmp_path / "target.fasta",
            manifest_out=tmp_path / "manifest.json",
            scores_out=tmp_path / "empty.tsv",
        )


def test_zero_designable_positions_fails(tmp_path: Path) -> None:
    fasta = tmp_path / "noop.fasta"
    fasta.write_text(
        ">noop, score=1.0, fixed_chains=[], designed_chains=['A'], model_name=v_48_020\n"
        "ACDEF\n"
        ">T=0.1, sample=0, score=1.0, seq_recovery=1.0\n"
        "ACDEF\n",
        encoding="utf-8",
    )
    specs = _write_specs(tmp_path / "specs.json", [])
    with pytest.raises(ValueError, match="0 designable positions"):
        adapter.convert(
            fasta_path=fasta,
            res_specs_path=specs,
            source_structure="noop",
            engine="proteinmpnn",
            code="pmpnn",
            variant="v48020",
            checkpoint="/weights/ProteinMPNN/v_48_020.pt",
            complex_out_dir=tmp_path / "complex",
            binder_out_dir=tmp_path / "binders",
            target_fasta_out=tmp_path / "target.fasta",
            manifest_out=tmp_path / "manifest.json",
            scores_out=tmp_path / "noop.tsv",
        )


def test_all_identical_to_native_warns_not_fails(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    fasta = tmp_path / "same.fasta"
    fasta.write_text(
        ">same, score=1.0, fixed_chains=[], designed_chains=['A'], model_name=v_48_020\n"
        "ACDEF\n"
        ">T=0.1, sample=0, score=1.0, seq_recovery=1.0\n"
        "ACDEF\n",
        encoding="utf-8",
    )
    specs = _write_specs(
        tmp_path / "specs.json",
        [{"chain": "A", "resid": 1, "WTAA": "A", "MutTo": "all"}],
    )
    with caplog.at_level("WARNING"):
        manifest = adapter.convert(
            fasta_path=fasta,
            res_specs_path=specs,
            source_structure="same",
            engine="proteinmpnn",
            code="pmpnn",
            variant="v48020",
            checkpoint="/weights/ProteinMPNN/v_48_020.pt",
            complex_out_dir=tmp_path / "complex",
            binder_out_dir=tmp_path / "binders",
            target_fasta_out=tmp_path / "target.fasta",
            manifest_out=tmp_path / "manifest.json",
            scores_out=tmp_path / "same.tsv",
        )
    assert manifest["refold_mode"] == "whole"
    assert any("byte-identical to native" in rec.message for rec in caplog.records)
