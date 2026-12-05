"""unrecognized_residues() in bin/bindcraft/bindcraft_scoring.py.

PyRosetta is initialised with -ignore_unrecognized_res, which is what lets a
glycosylated complex be scored at all - but it means a component Rosetta has no
params for is skipped rather than raising. On a real 6XNG design that is the BMA
at the branch point of one N-glycan: the NAGs load and the mannose does not. This
checks the detector that turns that into a reported gap.

The module is read without importing it, because importing it needs PyRosetta.
"""

import ast
from pathlib import Path

_SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "bindcraft" / "bindcraft_scoring.py"


def _load_function(name):
    """Compile one top-level function out of the script, without its imports."""
    tree = ast.parse(_SCRIPT.read_text())
    node = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name)
    namespace = {}
    exec(compile(ast.Module(body=[node], type_ignores=[]), str(_SCRIPT), "exec"), namespace)
    return namespace[name]


class FakePdbInfo:
    def __init__(self, residues):
        self._residues = residues

    def chain(self, i):
        return self._residues[i - 1][0]

    def number(self, i):
        return self._residues[i - 1][1]

    def icode(self, _i):
        return " "


class FakePose:
    """Just enough of a pose: which residues Rosetta actually loaded."""

    def __init__(self, residues):
        self._residues = residues

    def total_residue(self):
        return len(self._residues)

    def pdb_info(self):
        return FakePdbInfo(self._residues)


def _pdb(tmp_path, rows):
    tmp_path = Path(tmp_path)
    tmp_path.mkdir(parents=True, exist_ok=True)
    lines = []
    for serial, (record, name, res, chain, resseq) in enumerate(rows, start=1):
        lines.append(
            f"{record:<6s}{serial:>5d} {name:<4s} {res:>3s} {chain}{resseq:>4d}    "
            f"{0.0:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00 50.00"
        )
    path = tmp_path / "model.pdb"
    path.write_text("\n".join(lines) + "\nEND\n")
    return str(path)


def test_a_component_rosetta_skipped_is_named_and_counted(tmp_path):
    fn = _load_function("unrecognized_residues")
    pdb = _pdb(
        tmp_path,
        [
            ("ATOM", "CA", "ALA", "A", 1),
            ("HETATM", "C1", "NAG", "E", 1),
            ("HETATM", "C1", "NAG", "E", 2),
            ("HETATM", "C1", "BMA", "E", 3),
            ("HETATM", "C1", "BMA", "F", 1),
        ],
    )
    # Rosetta loaded the alanine and both NAGs, and skipped the two mannoses.
    pose = FakePose([("A", 1), ("E", 1), ("E", 2)])
    assert fn(pdb, pose) == {"BMA": 2}


def test_nothing_skipped_reports_nothing(tmp_path):
    fn = _load_function("unrecognized_residues")
    pdb = _pdb(tmp_path, [("ATOM", "CA", "ALA", "A", 1), ("ATOM", "CA", "GLY", "A", 2)])
    assert fn(pdb, FakePose([("A", 1), ("A", 2)])) == {}


def test_a_residue_is_counted_once_however_many_atoms_it_has(tmp_path):
    fn = _load_function("unrecognized_residues")
    pdb = _pdb(
        tmp_path,
        [("HETATM", name, "BMA", "E", 1) for name in ("C1", "C2", "C3", "O5")],
    )
    assert fn(pdb, FakePose([])) == {"BMA": 1}


def test_the_relaxed_file_cannot_find_its_own_missing_residue(tmp_path):
    """Why score_interface diffs against the structure as it arrived.

    FastRelax builds a pose, which drops the BMA, and dumps that pose back out. The
    relaxed file therefore has no BMA either, so comparing it with a pose loaded from
    it reports nothing. Only the pre-relax file still records what was lost.
    """
    fn = _load_function("unrecognized_residues")
    rows = [("ATOM", "CA", "ALA", "A", 1), ("HETATM", "C1", "NAG", "E", 1)]
    relaxed = _pdb(tmp_path, rows)
    original = _pdb(tmp_path / "orig", rows + [("HETATM", "C1", "BMA", "E", 2)])
    pose = FakePose([("A", 1), ("E", 1)])

    assert fn(relaxed, pose) == {}
    assert fn(original, pose) == {"BMA": 1}


def test_score_interface_is_given_the_unrelaxed_structure():
    """The wiring the test above argues for, which no pyrosetta-free test can run."""
    tree = ast.parse(_SCRIPT.read_text())
    call = next(
        n
        for n in ast.walk(tree)
        if isinstance(n, ast.Call)
        and isinstance(n.func, ast.Name)
        and n.func.id == "score_interface"
    )
    source_pdb = next(k for k in call.keywords if k.arg == "source_pdb")
    assert isinstance(source_pdb.value, ast.Name) and source_pdb.value.id == "pdb_file"
    assert isinstance(call.args[0], ast.Name) and call.args[0].id == "relaxed_pdb_path"
