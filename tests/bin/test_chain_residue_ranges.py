import gzip
from pathlib import Path

import pytest

import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin" / "inverse_fold"))
import chain_residue_ranges as crr


def _pdb_line(serial: int, chain: str, resseq: int, icode: str = " ", resname: str = "ALA") -> str:
    return (
        f"ATOM  {serial:5d}  CA  {resname:>3s} {chain:1s}{resseq:4d}{icode:1s}   "
        f"  1.000   2.000   3.000  1.00 20.00           C\n"
    )


def _write_pdb(path: Path, lines: list[str], gzipped: bool = False) -> Path:
    content = "".join(lines) + "END\n"
    if gzipped:
        with gzip.open(path, "wt", encoding="utf-8") as fh:
            fh.write(content)
    else:
        path.write_text(content, encoding="utf-8")
    return path


def test_contiguous_chain(tmp_path: Path) -> None:
    lines = [_pdb_line(i, "A", i) for i in range(1, 6)] + [
        _pdb_line(10 + i, "B", i) for i in range(1, 4)
    ]
    pdb = _write_pdb(tmp_path / "complex.pdb", lines)
    assert crr.build_designable_res(str(pdb), ["B"]) == "B1-B3"
    assert crr.build_designable_res(str(pdb), ["A", "B"]) == "A1-A5,B1-B3"


def test_numbering_gap_and_single_residue(tmp_path: Path) -> None:
    lines = (
        [_pdb_line(i, "A", i) for i in range(1, 4)]
        + [_pdb_line(10, "A", 10)]
        + [_pdb_line(15 + i, "A", 15 + i) for i in range(3)]
    )
    pdb = _write_pdb(tmp_path / "gapped.pdb", lines)
    assert crr.build_designable_res(str(pdb), ["A"]) == "A1-A3,A10,A15-A17"


def test_gzipped_pdb(tmp_path: Path) -> None:
    lines = [_pdb_line(i, "H", 50 + i) for i in range(1, 5)]
    pdb = _write_pdb(tmp_path / "ab.pdb.gz", lines, gzipped=True)
    assert crr.build_designable_res(str(pdb), ["H"]) == "H51-H54"


def test_insertion_code_rejected_with_clear_error(tmp_path: Path) -> None:
    lines = [
        _pdb_line(1, "H", 52),
        _pdb_line(2, "H", 52, "A"),
    ]
    pdb = _write_pdb(tmp_path / "icode.pdb", lines)
    with pytest.raises(ValueError, match="insertion codes.*H52A"):
        crr.build_designable_res(str(pdb), ["H"])


def test_negative_residue_number_rejected(tmp_path: Path) -> None:
    lines = [_pdb_line(1, "A", -2), _pdb_line(2, "A", 1)]
    pdb = _write_pdb(tmp_path / "neg.pdb", lines)
    with pytest.raises(ValueError, match="negative residue numbers.*A-2"):
        crr.build_designable_res(str(pdb), ["A"])


def test_missing_chain_raises(tmp_path: Path) -> None:
    pdb = _write_pdb(tmp_path / "mono.pdb", [_pdb_line(1, "A", 1)])
    with pytest.raises(ValueError, match="not found.*available protein chains: A"):
        crr.build_designable_res(str(pdb), ["B"])
