"""Residue handling in bin/pdb_to_fasta.py.

A modified residue read as X, or an unknown residue dropped outright, silently
shifts every sequence check downstream of it, so the mapping is pinned here.
"""

import importlib.util
import sys
from pathlib import Path

import pytest

_BIN = Path(__file__).resolve().parents[2] / "bin"


def _load():
    spec = importlib.util.spec_from_file_location("pdb_to_fasta", _BIN / "pdb_to_fasta.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["pdb_to_fasta"] = mod
    spec.loader.exec_module(mod)
    return mod


def _atom(serial: int, atom: str, resname: str, chain: str, resseq: int, y: float) -> str:
    record = "HETATM" if resname in ("MSE", "NAG", "DA") else "ATOM  "
    return (
        f"{record}{serial:>5d} {atom:<4s} {resname:>3s} {chain}{resseq:>4d}    "
        f"{0.0:>8.3f}{y:>8.3f}{0.0:>8.3f}{1.0:>6.2f}{0.0:>6.2f}          "
        f"{atom[0]:>2s}"
    )


@pytest.fixture
def structure(tmp_path: Path) -> Path:
    lines = [
        _atom(1, "CA", "ALA", "A", 1, 0.0),
        _atom(2, "CA", "MSE", "A", 2, 1.0),
        _atom(3, "CA", "UNK", "A", 3, 2.0),
        _atom(4, "CA", "SEP", "A", 4, 3.0),
        _atom(5, "CA", "GLY", "A", 5, 4.0),
        _atom(6, "C1", "DA", "B", 1, 10.0),
        _atom(7, "C1", "NAG", "C", 1, 20.0),
        "END",
    ]
    path = tmp_path / "design.pdb"
    path.write_text("\n".join(lines) + "\n")
    return path


def test_modified_residues_keep_their_parent_letter(structure: Path) -> None:
    mod = _load()
    seqs = mod.get_chain_sequences(str(structure))
    # MSE->M and SEP->S, not X; UNK takes a position as X rather than vanishing.
    assert seqs["A"] == "AMXSG"


def test_non_protein_chains_are_absent(structure: Path) -> None:
    mod = _load()
    seqs = mod.get_chain_sequences(str(structure))
    assert "B" not in seqs and "C" not in seqs


def test_requested_chain_with_no_protein_is_an_error(structure: Path, tmp_path: Path) -> None:
    mod = _load()
    with pytest.raises(SystemExit) as excinfo:
        mod.write_fasta([str(structure)], ["B"], str(tmp_path / "out.fasta"))
    assert "B" in str(excinfo.value)
    assert not (tmp_path / "out.fasta").exists()


def test_requested_protein_chain_still_writes(structure: Path, tmp_path: Path) -> None:
    mod = _load()
    out = tmp_path / "out.fasta"
    mod.write_fasta([str(structure)], ["A"], str(out))
    assert out.read_text() == ">design\nAMXSG\n"


def test_per_chain_writes_one_record_per_protein_chain(structure: Path, tmp_path: Path) -> None:
    """--method fold reads a complex as one record per chain.

    Without --per-chain the all-chains path also emits a combined '*'-joined record,
    which a fold would take as an extra chain on top of the real ones.
    """
    mod = _load()
    out = tmp_path / "out.fasta"
    # Two protein chains, so the combined record exists to be suppressed.
    lines = structure.read_text().splitlines()[:-1]
    lines.append(_atom(8, "CA", "TRP", "D", 1, 30.0))
    lines.append("END")
    multi = tmp_path / "complex.pdb"
    multi.write_text("\n".join(lines) + "\n")

    mod.write_fasta([str(multi)], None, str(out), per_chain=True)
    assert out.read_text() == ">complex_A\nAMXSG\n>complex_D\nW\n"


def test_without_per_chain_the_combined_record_is_still_written(
    structure: Path, tmp_path: Path
) -> None:
    mod = _load()
    out = tmp_path / "out.fasta"
    lines = structure.read_text().splitlines()[:-1]
    lines.append(_atom(8, "CA", "TRP", "D", 1, 30.0))
    lines.append("END")
    multi = tmp_path / "complex.pdb"
    multi.write_text("\n".join(lines) + "\n")

    mod.write_fasta([str(multi)], None, str(out))
    assert out.read_text().startswith(">complex\nAMXSG*W\n")
