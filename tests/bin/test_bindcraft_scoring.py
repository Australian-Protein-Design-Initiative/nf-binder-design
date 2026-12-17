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

import pytest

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


# --- chain_list ----------------------------------------------------------------
#
# RFD4-Proteina designs more than one chain at a time, so the binder can be an
# assembly. PyRosetta's ChainSelector already takes "D,E" (checked against the
# library), but the Biopython paths below have to iterate the chains themselves.


def test_chain_list_forms():
    fn = _load_function("chain_list")
    assert fn("D") == ["D"]
    assert fn("D,E") == ["D", "E"]
    assert fn(["D", "E"]) == ["D", "E"]
    assert fn("") == []


def test_chain_list_drops_empty_fields():
    fn = _load_function("chain_list")
    assert fn("D,,E") == ["D", "E"]


# --- interface residues span every binder chain --------------------------------


class FakeAtom:
    def __init__(self, coord, residue):
        self.coord = coord
        self._residue = residue

    def get_parent(self):
        return self._residue


class FakeResidue:
    def __init__(self, resname, number, chain):
        self._resname = resname
        self.id = (" ", number, " ")
        self._chain = chain

    def get_resname(self):
        return self._resname

    def get_parent(self):
        return self._chain


class FakeChain:
    def __init__(self, id):
        self.id = id


def test_interface_residues_keys_carry_the_chain(tmp_path):
    """Two binder chains both number from 1, so the number alone would merge them.

    This is the key the secondary-structure pass looks residues up by, so a collision
    would report chain E's interface residues as chain D's.
    """
    import numpy as np

    mod_src = _SCRIPT.read_text()
    tree = ast.parse(mod_src)
    wanted = {"chain_list", "interface_residues"}
    nodes = [
        n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in wanted
    ]
    ns = {
        "np": np,
        "logging": __import__("logging"),
        "three_to_one_map": {"ALA": "A", "GLY": "G"},
    }

    # Stand-ins for the two Biopython entry points and the KD tree, so the chain
    # bookkeeping can be checked without Biopython or scipy.
    chain_d, chain_e = FakeChain("D"), FakeChain("E")
    res_d = FakeResidue("ALA", 1, chain_d)
    res_e = FakeResidue("GLY", 1, chain_e)
    res_t = FakeResidue("ALA", 1, FakeChain("A"))
    atoms = {
        "D": [FakeAtom([0.0, 0.0, 0.0], res_d)],
        "E": [FakeAtom([1.0, 0.0, 0.0], res_e)],
        "A": [FakeAtom([0.5, 0.0, 0.0], res_t)],
    }

    class FakeModel(dict):
        pass

    model = FakeModel({"D": chain_d, "E": chain_e, "A": FakeChain("A")})

    class FakeStructure:
        def __getitem__(self, _i):
            return model

    ns["PDBParser"] = lambda QUIET=True: type(
        "P", (), {"get_structure": lambda _s, _n, _f: FakeStructure()}
    )()
    ns["Selection"] = type(
        "S", (), {"unfold_entities": staticmethod(lambda c, _l: atoms[c.id])}
    )

    class FakeTree:
        def __init__(self, coords):
            self.coords = coords

        def query_ball_tree(self, other, cutoff):
            return [
                [j for j, t in enumerate(other.coords) if abs(s[0] - t[0]) <= cutoff]
                for s in self.coords
            ]

    ns["cKDTree"] = FakeTree
    exec(
        compile(ast.Module(body=nodes, type_ignores=[]), str(_SCRIPT), "exec"), ns
    )

    got = ns["interface_residues"]("model.pdb", "D,E", target_chains_str="A")
    assert got == {("D", 1): "A", ("E", 1): "G"}


def test_the_rosetta_interface_string_puts_every_binder_chain_on_one_side():
    """Rosetta takes "DE_ABC": binder side, underscore, target side."""
    tree = ast.parse(_SCRIPT.read_text())
    fn = next(
        n
        for n in ast.walk(tree)
        if isinstance(n, ast.FunctionDef) and n.name == "score_interface"
    )
    src = ast.unparse(fn)
    assert "''.join(chain_list(binder_chain))" in src


def test_clash_score_excludes_target_glycan_and_zinc_but_catches_binder_clash(tmp_path):
    pytest.importorskip("Bio")
    from scipy.spatial import cKDTree
    from Bio.PDB.PDBParser import PDBParser

    tree = ast.parse(_SCRIPT.read_text())
    keep = {"chain_list", "calculate_clash_score"}
    nodes = [
        n for n in tree.body
        if (isinstance(n, ast.FunctionDef) and n.name in keep)
        or (
            isinstance(n, ast.Assign)
            and any(isinstance(t, ast.Name) and t.id in ("_METAL_ELEMENTS", "_COORDINATING_ELEMENTS") for t in n.targets)
        )
    ]
    ns = {"PDBParser": PDBParser, "cKDTree": cKDTree}
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(_SCRIPT), "exec"), ns)

    # Target chain A (ASN + CYS), glycan chain E (NAG covalently attached at 1.43 A),
    # zinc chain F (coordinated at 2.30 A), and binder chain B (clashing with A at 1.5 A).
    pdb_ok = tmp_path / "no_binder_clash.pdb"
    pdb_ok.write_text(
        "ATOM      1  ND2 ASN A  15       0.000   0.000   0.000  1.00 90.00           N\n"
        "HETATM    2  C1  NAG E   1       1.430   0.000   0.000  1.00 90.00           C\n"
        "ATOM      3  SG  CYS A  30      20.000   0.000   0.000  1.00 90.00           S\n"
        "HETATM    4  ZN   ZN F   1      22.300   0.000   0.000  1.00 90.00          ZN\n"
        "ATOM      5  CA  ALA B   1      50.000   0.000   0.000  1.00 90.00           C\n"
        "END\n"
    )
    assert ns["calculate_clash_score"](str(pdb_ok), binder_chain="B") == 0

    pdb_clash = tmp_path / "binder_clash.pdb"
    pdb_clash.write_text(
        pdb_ok.read_text().replace("50.000", "2.500")  # B:CA at 1.07 A from NAG:C1
    )
    assert ns["calculate_clash_score"](str(pdb_clash), binder_chain="B") >= 1
