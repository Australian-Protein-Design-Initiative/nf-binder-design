"""The spec overlay in bin/fold/fold_spec.py.

The spec is in the design's chain lettering, the fold input is in positional
lettering, and the join between them is a sequence match. What these guard is
that a chain which does not match is left out loudly rather than mapped onto
whichever letter happened to be free - a glycan on the wrong protein folds and
scores perfectly well.
"""

import importlib.util
import sys
from pathlib import Path

import pytest

_SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "fold" / "fold_spec.py"


def _load():
    spec = importlib.util.spec_from_file_location("fold_spec", _SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["fold_spec"] = mod
    spec.loader.exec_module(mod)
    return mod


TARGET_1 = "MKNYTFRCLQMSSFANRCLQM"
TARGET_2 = "GGSAWETRQKLPDEFGHIKLM"
DESIGN_BINDER = "PPPEEELLLKKKAAAVVVWWW"
OTHER_BINDER = "QQQDDDIIIRRRTTTYYYNNN"


def _spec():
    """Design lettering: A and D targets, B the binder, E and F glycans."""
    return {
        "sequences": [
            {"protein": {"id": "A", "sequence": TARGET_1}},
            {"protein": {"id": "B", "sequence": DESIGN_BINDER}},
            {"protein": {"id": "D", "sequence": TARGET_2}},
            {"ligand": {"id": ["E", "F"], "ccdCodes": ["NAG", "NAG"]}},
        ],
        "bondedAtomPairs": [
            [["A", 3, "ND2"], ["E", 1, "C1"]],
            [["D", 10, "ND2"], ["F", 1, "C1"]],
            [["E", 1, "O4"], ["E", 2, "C1"]],
        ],
    }


def test_targets_map_by_sequence_and_the_spec_binder_drops_out():
    mod = _load()
    # The fold input is target_1, target_2, then this design's own binder.
    ov = mod.build_overlay(_spec(), [TARGET_1, TARGET_2, OTHER_BINDER])
    assert ov.chain_map["A"] == "A"
    assert ov.chain_map["D"] == "B"
    assert ov.unmatched_spec_chains == ["B"]
    assert ov.unmatched_run_chains == ["C"]


def test_the_glycans_take_the_ids_after_the_fasta_chains():
    mod = _load()
    ov = mod.build_overlay(_spec(), [TARGET_1, TARGET_2, OTHER_BINDER])
    assert [(e.chain_id, e.spec_chain_id, e.ccd_codes) for e in ov.entities] == [
        ("D", "E", ["NAG", "NAG"]),
        ("E", "F", ["NAG", "NAG"]),
    ]


def test_bonds_are_relabelled_without_renumbering():
    mod = _load()
    ov = mod.build_overlay(_spec(), [TARGET_1, TARGET_2, OTHER_BINDER])
    assert [
        (b.chain_id1, b.res1, b.atom1, b.chain_id2, b.res2, b.atom2) for b in ov.bonds
    ] == [
        ("A", 3, "ND2", "D", 1, "C1"),
        ("B", 10, "ND2", "E", 1, "C1"),
        ("D", 1, "O4", "D", 2, "C1"),
    ]


def test_a_chain_order_that_differs_from_the_spec_still_matches():
    mod = _load()
    # targets.fasta can list the targets in any order; the match is on sequence.
    ov = mod.build_overlay(_spec(), [TARGET_2, OTHER_BINDER, TARGET_1])
    assert ov.chain_map["D"] == "A"
    assert ov.chain_map["A"] == "C"
    bond = next(b for b in ov.bonds if b.atom1 == "ND2" and b.res1 == 3)
    assert bond.chain_id1 == "C"


def test_a_bond_on_a_dropped_chain_is_dropped_not_moved():
    mod = _load()
    spec = _spec()
    # A disulphide inside the spec design's own binder: no sibling design has it.
    spec["bondedAtomPairs"].append([["B", 2, "SG"], ["B", 9, "SG"]])
    with pytest.raises(ValueError, match="would be dropped"):
        mod.build_overlay(spec, [TARGET_1, TARGET_2, OTHER_BINDER], on_unsupported="error")
    ov = mod.build_overlay(spec, [TARGET_1, TARGET_2, OTHER_BINDER], on_unsupported="drop")
    assert ov.dropped_bonds == [[["B", 2, "SG"], ["B", 9, "SG"]]]
    assert all("B" not in (b.chain_id1, b.chain_id2) or b.res1 != 2 for b in ov.bonds)


def test_a_modified_residue_matches_its_parent_letter():
    mod = _load()
    # pdb_to_fasta reads SEP as S; the spec writes X plus a modification.
    spec = {
        "sequences": [
            {
                "protein": {
                    "id": "A",
                    "sequence": "MKNYTFRCLQMSSFANRCLQX",
                    "modifications": [{"ptmType": "SEP", "ptmPosition": 21}],
                }
            }
        ]
    }
    ov = mod.build_overlay(spec, [TARGET_1])
    assert ov.chain_map == {"A": "A"}
    assert ov.modifications == {"A": [(21, "SEP")]}


def test_a_nucleic_acid_target_chain_is_carried_rather_than_matched():
    mod = _load()
    # A DNA chain is a polymer, but not one a protein FASTA can hold. It is carried
    # like a glycan rather than matched against a FASTA record, and a protein binder
    # can then be refolded against a target that has one.
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": TARGET_1}},
            {"dna": {"id": ["B", "C"], "sequence": "GATTACA"}},
            {"ligand": {"id": "D", "ccdCodes": ["ZN"]}},
        ],
        "bondedAtomPairs": [[["B", 3, "N7"], ["D", 1, "ZN"]]],
    }
    ov = mod.build_overlay(spec, [TARGET_1, OTHER_BINDER])
    assert [(e.chain_id, e.kind, e.sequence or e.ccd_codes) for e in ov.entities] == [
        ("C", "dna", "GATTACA"),
        ("D", "dna", "GATTACA"),
        ("E", "ligand", ["ZN"]),
    ]
    assert ov.unmatched_spec_chains == []
    bond = ov.bonds[0]
    assert (bond.chain_id1, bond.res1, bond.chain_id2) == ("C", 3, "E")


def test_more_chains_than_letters_is_an_error():
    mod = _load()
    spec = {"sequences": [{"ligand": {"id": [str(i) for i in range(5)], "ccdCodes": ["NAG"]}}]}
    with pytest.raises(ValueError, match="more than the"):
        mod.build_overlay(spec, [TARGET_1] * 24)


def test_an_empty_spec_is_an_empty_overlay():
    mod = _load()
    ov = mod.build_overlay({"sequences": []}, [TARGET_1, OTHER_BINDER])
    assert not ov
    assert ov.unmatched_run_chains == ["A", "B"]


def test_subsequence_match_shifts_bonds_and_modifications():
    mod = _load()
    full_target = "ZZZZZ" + TARGET_1 + "WWWW"
    spec = {
        "sequences": [
            {
                "protein": {
                    "id": "A",
                    "sequence": "MKNYTFRCLQMSSFANRCLQX",
                    "modifications": [{"ptmType": "SEP", "ptmPosition": 21}],
                }
            },
            {"protein": {"id": "B", "sequence": DESIGN_BINDER}},
            {"ligand": {"id": "E", "ccdCodes": ["NAG", "NAG"]}},
        ],
        "bondedAtomPairs": [
            [["A", 3, "ND2"], ["E", 1, "C1"]],
            [["A", 8, "SG"], ["A", 19, "SG"]],
        ],
    }
    ov = mod.build_overlay(spec, [full_target, OTHER_BINDER])
    assert ov.chain_map["A"] == "A"
    assert ov.unmatched_run_chains == ["B"]
    assert ov.modifications == {"A": [(26, "SEP")]}
    assert [(b.chain_id1, b.res1, b.atom1, b.chain_id2, b.res2, b.atom2) for b in ov.bonds] == [
        ("A", 8, "ND2", "C", 1, "C1"),
        ("A", 13, "SG", "A", 24, "SG"),
    ]


def test_ambiguous_repeated_subsequence_is_not_shifted():
    mod = _load()
    repeat_unit = "ACDEFGHIKL"
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": repeat_unit}},
            {"ligand": {"id": "E", "ccdCodes": ["NAG"]}},
        ],
        "bondedAtomPairs": [[["A", 2, "ND2"], ["E", 1, "C1"]]],
    }
    ov = mod.build_overlay(spec, [repeat_unit + repeat_unit], on_unsupported="drop")
    assert "A" not in ov.chain_map
    assert ov.unmatched_spec_chains == ["A"]
    assert len(ov.dropped_bonds) == 1


def _load_bin_fold(name: str):
    bin_fold = str(Path(__file__).resolve().parents[2] / "bin" / "fold")
    if bin_fold not in sys.path:
        sys.path.insert(0, bin_fold)
    return importlib.import_module(name)


def test_make_af3_input_with_and_without_spec(tmp_path):
    import json

    make_af3 = _load_bin_fold("make_af3_input")
    fasta = tmp_path / "pair.fasta"
    fasta.write_text(f">t\n{'ZZZZZ' + TARGET_1}\n>b\n{OTHER_BINDER}\n")
    spec = {
        "sequences": [
            {
                "protein": {
                    "id": "A",
                    "sequence": "MKNYTFRCLQMSSFANRCLQX",
                    "modifications": [{"ptmType": "SEP", "ptmPosition": 21}],
                }
            },
            {"dna": {"id": "C", "sequence": "GATTACA"}},
            {"ligand": {"id": "E", "ccdCodes": ["NAG", "NAG"]}},
        ],
        "bondedAtomPairs": [[["A", 3, "ND2"], ["E", 1, "C1"]]],
    }
    spec_path = tmp_path / "spec.json"
    spec_path.write_text(json.dumps(spec))

    plain = make_af3.make_af3_input(fasta, "job", tmp_path, seed=42)
    assert len(plain["sequences"]) == 2
    assert "bondedAtomPairs" not in plain

    with_spec = make_af3.make_af3_input(fasta, "job", tmp_path, seed=42, spec_path=spec_path)
    assert len(with_spec["sequences"]) == 4
    assert with_spec["sequences"][0]["protein"]["modifications"] == [
        {"ptmType": "SEP", "ptmPosition": 26}
    ]
    assert with_spec["sequences"][2] == {"dna": {"id": "C", "sequence": "GATTACA"}}
    assert with_spec["sequences"][3] == {"ligand": {"id": "D", "ccdCodes": ["NAG", "NAG"]}}
    assert with_spec["bondedAtomPairs"] == [[["A", 8, "ND2"], ["D", 1, "C1"]]]


def test_make_protenix_input_with_and_without_spec(tmp_path):
    import json

    make_px = _load_bin_fold("make_protenix_input")
    fasta = tmp_path / "pair.fasta"
    fasta.write_text(f">t\n{'ZZZZZ' + TARGET_1}\n>b\n{OTHER_BINDER}\n")
    spec = {
        "sequences": [
            {
                "protein": {
                    "id": "A",
                    "sequence": "MKNYTFRCLQMSSFANRCLQX",
                    "modifications": [{"ptmType": "SEP", "ptmPosition": 21}],
                }
            },
            {"dna": {"id": "C", "sequence": "GATTACA"}},
            {"ligand": {"id": "E", "ccdCodes": ["NAG", "NAG"]}},
        ],
        "bondedAtomPairs": [[["A", 3, "ND2"], ["E", 1, "C1"]]],
    }
    spec_path = tmp_path / "spec.json"
    spec_path.write_text(json.dumps(spec))

    plain = make_px.make_protenix_input(fasta, "job", out_dir=tmp_path)
    assert len(plain["sequences"]) == 2
    assert "covalent_bonds" not in plain

    with_spec = make_px.make_protenix_input(fasta, "job", out_dir=tmp_path, spec_path=spec_path)
    assert len(with_spec["sequences"]) == 4
    assert with_spec["sequences"][0]["proteinChain"]["modifications"] == [
        {"ptmType": "CCD_SEP", "ptmPosition": 26}
    ]
    assert with_spec["sequences"][2] == {"dnaSequence": {"sequence": "GATTACA", "count": 1}}
    assert with_spec["sequences"][3] == {"ligand": {"ligand": "CCD_NAG_NAG", "count": 1}}
    assert with_spec["covalent_bonds"] == [
        {
            "entity1": "1",
            "copy1": 1,
            "position1": "8",
            "atom1": "ND2",
            "entity2": "4",
            "copy2": 1,
            "position2": "1",
            "atom2": "C1",
        }
    ]


def test_make_openfold3_input_dna_and_single_ccd_supported(tmp_path):
    import json

    make_of3 = _load_bin_fold("make_openfold3_input")
    fasta = tmp_path / "pair.fasta"
    fasta.write_text(f">t\n{TARGET_1}\n>b\n{OTHER_BINDER}\n")
    spec = {
        "sequences": [
            {
                "protein": {
                    "id": "A",
                    "sequence": "MKNYTFRCLQMSSFANRCLQX",
                    "modifications": [{"ptmType": "SEP", "ptmPosition": 21}],
                }
            },
            {"dna": {"id": "C", "sequence": "GATTACA"}},
            {"ligand": {"id": "D", "ccdCodes": ["ZN"]}},
        ]
    }
    spec_path = tmp_path / "spec.json"
    spec_path.write_text(json.dumps(spec))

    q = make_of3.make_openfold3_input(fasta, "lat", tmp_path, spec_path=spec_path)
    chains = q["queries"]["lat"]["chains"]
    assert len(chains) == 4
    assert chains[0]["non_canonical_residues"] == {"21": "SEP"}
    assert chains[2] == {"molecule_type": "dna", "chain_ids": ["C"], "sequence": "GATTACA"}
    assert chains[3] == {"molecule_type": "ligand", "chain_ids": ["D"], "ccd_codes": ["ZN"]}


def test_make_openfold3_input_rejects_or_drops_multi_ccd(tmp_path):
    import json

    make_of3 = _load_bin_fold("make_openfold3_input")
    fasta = tmp_path / "pair.fasta"
    fasta.write_text(f">t\n{TARGET_1}\n>b\n{OTHER_BINDER}\n")
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": TARGET_1}},
            {"dna": {"id": "C", "sequence": "GATTACA"}},
            {"ligand": {"id": "E", "ccdCodes": ["NAG", "NAG"]}},
        ],
        "bondedAtomPairs": [[["A", 3, "ND2"], ["E", 1, "C1"]]],
    }
    spec_path = tmp_path / "spec.json"
    spec_path.write_text(json.dumps(spec))

    with pytest.raises(ValueError, match="multi-CCD"):
        make_of3.make_openfold3_input(fasta, "glyco", tmp_path, spec_path=spec_path)

    dropped = make_of3.make_openfold3_input(
        fasta, "glyco", tmp_path, spec_path=spec_path, on_unsupported="drop"
    )
    chains = dropped["queries"]["glyco"]["chains"]
    assert [c["molecule_type"] for c in chains] == ["protein", "protein", "dna"]


def test_af3_rna_sets_empty_unpaired_msa_and_user_ccd_bumps_version(tmp_path):
    import json

    make_af3 = _load_bin_fold("make_af3_input")
    fasta = tmp_path / "mono.fasta"
    fasta.write_text(f">t\n{TARGET_1}\n")
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": TARGET_1}},
            {"rna": {"id": "R", "sequence": "AUGCAUGC"}},
        ],
        "userCCD": "data_MYL\n",
    }
    spec_path = tmp_path / "spec.json"
    spec_path.write_text(json.dumps(spec))
    out = make_af3.make_af3_input(fasta, "test", tmp_path, [1], spec_path=spec_path)
    assert out["version"] == 3
    assert out["userCCD"] == "data_MYL\n"
    rna_entry = next(e["rna"] for e in out["sequences"] if "rna" in e)
    assert rna_entry["unpairedMsa"] == ""


def test_sequences_match_is_case_insensitive_and_rejects_all_x():
    fs = _load()
    assert fs.sequences_match("acdefg", "ACDEFG")
    assert not fs.sequences_match("XXXXX", "ACDEF")
    assert not fs.sequences_match("ACDEF", "XXXXX")


def test_check_spec_bonds_uses_modifications_and_allows_smiles(tmp_path):
    pytest.importorskip("biotite")
    csb_spec = importlib.util.spec_from_file_location(
        "check_spec_bonds", _SCRIPT.parents[1] / "refold" / "check_spec_bonds.py"
    )
    csb = importlib.util.module_from_spec(csb_spec)
    csb_spec.loader.exec_module(csb)
    spec = {
        "sequences": [
            {
                "protein": {
                    "id": "A",
                    "sequence": "MASD",
                    "modifications": [{"ptmType": "SEP", "ptmPosition": 3}],
                }
            },
            {"ligand": {"id": "L", "smiles": "CCO"}},
        ],
        "bondedAtomPairs": [[["A", 3, "P"], ["L", 1, "C1"]]],
    }
    errors, notes = csb.check(spec)
    assert errors == []
    assert any("SEP: ok" in n for n in notes)
    assert any("SMILES" in n for n in notes)


def test_short_binder_subsequence_does_not_transfer_crosslink():
    mod = _load()
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": TARGET_1}},
            {"protein": {"id": "B", "sequence": "ACC"}},
        ],
        "bondedAtomPairs": [[["A", 1, "SG"], ["B", 3, "SG"]]],
    }
    with pytest.raises(ValueError, match="would be dropped"):
        mod.build_overlay(spec, [TARGET_1, "GACCG"], on_unsupported="error")
    ov = mod.build_overlay(spec, [TARGET_1, "GACCG"], on_unsupported="drop")
    assert "B" not in ov.chain_map
    assert ov.bonds == []


def test_prepare_inputs_rejects_missing_target_chain_and_gates_af2_ptms_bonds(tmp_path):
    import json
    import subprocess
    import sys

    repo = Path(__file__).resolve().parents[2]
    prep = repo / "bin" / "refold" / "prepare_inputs.py"
    designs_dir = tmp_path / "designs"
    designs_dir.mkdir()
    # Minimal 2-chain PDB (target A, binder B)
    (designs_dir / "d1.pdb").write_text(
        "ATOM      1  CA  CYS A   1       0.000   0.000   0.000  1.00 90.00           C\n"
        "ATOM      2  CA  SER A   2       3.800   0.000   0.000  1.00 90.00           C\n"
        "ATOM      3  CA  ALA B   1      10.000   0.000   0.000  1.00 90.00           C\n"
        "END\n"
    )
    def _prep_args(out_dir: Path, target_chain: str, extra: list[str]) -> list[str]:
        out_dir.mkdir(exist_ok=True)
        return [
            sys.executable, str(prep),
            str(designs_dir),
            "--binder-chain", "B",
            "--target-chain", target_chain,
            "--targets-out", str(out_dir / "targets.fasta"),
            "--binders-out", str(out_dir / "binders.fasta"),
            "--target-chains-out", str(out_dir / "target_chains.tsv"),
            "--dropped-chains-out", str(out_dir / "dropped_chains.txt"),
            *extra,
        ]

    # 1. Missing target chain Q fails even when entities_missing_from is empty
    res_missing = subprocess.run(
        _prep_args(tmp_path / "out_missing", "A,Q", ["--entities-missing-from", ""]),
        capture_output=True, text=True, check=False,
    )
    assert res_missing.returncode != 0
    assert "Q" in res_missing.stderr

    # 2. AF2 strict mode rejects PTM + covalent bond in spec; drop mode records them
    spec_path = tmp_path / "spec.json"
    spec_path.write_text(json.dumps({
        "sequences": [
            {"protein": {"id": "A", "sequence": "CS", "modifications": [{"ptmType": "SEP", "ptmPosition": 2}]}},
            {"protein": {"id": "B", "sequence": "A"}},
        ],
        "bondedAtomPairs": [[["A", 1, "SG"], ["B", 1, "CB"]]],
    }))
    res_af2_strict = subprocess.run(
        _prep_args(
            tmp_path / "out_af2_strict",
            "A",
            ["--spec", str(spec_path), "--entities-missing-from", "af2", "--on-unsupported", "error"],
        ),
        capture_output=True, text=True, check=False,
    )
    assert res_af2_strict.returncode != 0
    assert "PTM" in res_af2_strict.stderr or "bond" in res_af2_strict.stderr

    out_drop = tmp_path / "out_af2_drop"
    res_af2_drop = subprocess.run(
        _prep_args(
            out_drop,
            "A",
            ["--spec", str(spec_path), "--entities-missing-from", "af2", "--on-unsupported", "drop"],
        ),
        capture_output=True, text=True, check=False,
    )
    assert res_af2_drop.returncode == 0, res_af2_drop.stderr
    dropped_lines = (out_drop / "dropped_chains.txt").read_text().splitlines()
    assert "PTMs" in dropped_lines and "bonds" in dropped_lines


def test_openfold3_and_chai1_reject_unsupported_polymer_bonds_in_strict_mode(tmp_path):
    import importlib.util
    import json

    repo = Path(__file__).resolve().parents[2]
    fasta = tmp_path / "pair.fasta"
    fasta.write_text(f">A\n{TARGET_1}\n>B\n{DESIGN_BINDER}\n")
    a3m_a = tmp_path / "a.a3m"
    a3m_b = tmp_path / "b.a3m"
    a3m_a.write_text(f">A\n{TARGET_1}\n")
    a3m_b.write_text(f">B\n{DESIGN_BINDER}\n")
    spec = tmp_path / "spec.json"
    spec.write_text(json.dumps({
        "sequences": [
            {"protein": {"id": "A", "sequence": TARGET_1}},
            {"protein": {"id": "B", "sequence": DESIGN_BINDER}},
        ],
        "bondedAtomPairs": [[["A", 1, "SG"], ["A", 5, "SG"]]],
    }))

    of3_spec = importlib.util.spec_from_file_location("make_openfold3_input", repo / "bin" / "fold" / "make_openfold3_input.py")
    of3_mod = importlib.util.module_from_spec(of3_spec)
    of3_spec.loader.exec_module(of3_mod)
    with pytest.raises(ValueError, match="polymer covalent bond"):
        of3_mod.make_openfold3_input(
            fasta, "cx", tmp_path / "of3_out",
            main_a3m_paths=[a3m_a, a3m_b],
            spec_path=spec, on_unsupported="error",
        )

    chai_spec = importlib.util.spec_from_file_location("make_chai1_input", repo / "bin" / "fold" / "make_chai1_input.py")
    chai_mod = importlib.util.module_from_spec(chai_spec)
    chai_spec.loader.exec_module(chai_mod)
    with pytest.raises(ValueError, match="intra-protein covalent bond"):
        chai_mod.make_chai1_input(fasta, spec, on_unsupported="error")


def test_strip_binder_chemistry_keeps_design_0_and_design_1_symmetric():
    import importlib.util

    repo = Path(__file__).resolve().parents[2]
    csb_spec = importlib.util.spec_from_file_location("check_spec_bonds", repo / "bin" / "refold" / "check_spec_bonds.py")
    csb = importlib.util.module_from_spec(csb_spec)
    csb_spec.loader.exec_module(csb)
    fs = _load()

    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": TARGET_1}},
            {
                "protein": {
                    "id": "B",
                    "sequence": DESIGN_BINDER,
                    "modifications": [{"ptmType": "SEP", "ptmPosition": 2}],
                }
            },
            {"ligand": {"id": "E", "ccdCodes": ["NAG"]}},
        ],
        "bondedAtomPairs": [
            [["A", 3, "ND2"], ["E", 1, "C1"]],
            [["A", 5, "SG"], ["B", 3, "SG"]],
        ],
    }
    assert csb.strip_binder_chemistry(spec, {"B"}) is True
    ov0 = fs.build_overlay(spec, [TARGET_1, DESIGN_BINDER])
    ov1 = fs.build_overlay(spec, [TARGET_1, OTHER_BINDER])
    assert ov0.modifications == {} and ov1.modifications == {}
    assert len(ov0.bonds) == 1 and len(ov1.bonds) == 1
    assert ov0.bonds[0].chain_id1 == "A" and ov0.bonds[0].chain_id2 == "C"
    assert ov1.bonds[0].chain_id1 == "A" and ov1.bonds[0].chain_id2 == "C"


def test_short_target_extension_and_role_boundary_matching():
    mod = _load()
    # 5-residue cropped target peptide inside a 15-residue --refold_target_fasta extension.
    short_target = "GYSFT"
    extended_target = "AAAAAGYSFTCCCCC"
    # Even if a binder contains short_target as a subsequence, role scoping blocks
    # cross-role matching when target/binder counts are provided.
    binder_with_subseq = "MMMMGYSFTNNNNN"
    spec = {
        "sequences": [
            {
                "protein": {
                    "id": "A",
                    "sequence": short_target,
                    "modifications": [{"ptmType": "SEP", "ptmPosition": 3}],
                }
            },
            {"protein": {"id": "B", "sequence": DESIGN_BINDER}},
        ],
    }
    # When design uses a plain binder and target is extended: target gets offset +5.
    ov = mod.build_overlay(
        spec,
        [extended_target, OTHER_BINDER],
        n_target_chains=1,
        spec_binder_chains=["B"],
    )
    assert ov.chain_map == {"A": "A"}
    assert ov.modifications == {"A": [(8, "SEP")]}

    # If target A wasn't present in run targets, binder slot containing short_target
    # must NOT steal spec target A's PTM.
    ov_blocked = mod.build_overlay(
        spec,
        ["ZZZZZZZZ", binder_with_subseq],
        n_target_chains=1,
        spec_binder_chains=["B"],
    )
    assert "A" not in ov_blocked.chain_map
    assert ov_blocked.modifications == {}


def test_chai1_gates_nucleic_acid_covalent_bonds(tmp_path):
    import importlib.util
    import json

    repo = Path(__file__).resolve().parents[2]
    fasta = tmp_path / "dna_lig.fasta"
    fasta.write_text(f">A\n{TARGET_1}\n")
    spec = tmp_path / "spec.json"
    spec.write_text(json.dumps({
        "sequences": [
            {"protein": {"id": "A", "sequence": TARGET_1}},
            {"dna": {"id": "C", "sequence": "GGTTGG"}},
            {"ligand": {"id": "H", "ccdCodes": ["NAG"]}},
        ],
        "bondedAtomPairs": [[["C", 1, "P"], ["H", 1, "C1"]]],
    }))

    chai_spec = importlib.util.spec_from_file_location("make_chai1_input", repo / "bin" / "fold" / "make_chai1_input.py")
    chai_mod = importlib.util.module_from_spec(chai_spec)
    chai_spec.loader.exec_module(chai_mod)

    with pytest.raises(ValueError, match="nucleic-acid covalent bond"):
        chai_mod.make_chai1_input(fasta, spec, on_unsupported="error")

    fasta_text, restraints, dropped, ligand_names = chai_mod.make_chai1_input(
        fasta, spec, on_unsupported="drop"
    )
    assert ">dna|name=B\nGGTTGG" in fasta_text
    assert restraints is None
    assert dropped == ["C:1-H:1"]
    assert ligand_names == {}  # saccharide NAG stays >glycan|, without broken restraint


def test_reversed_identical_chains_and_extended_target_through_engine_builders(tmp_path):
    import json

    make_af3 = _load_bin_fold("make_af3_input")
    make_chai = _load_bin_fold("make_chai1_input")

    # Spec has binder first (A, unmodified) and target second (B, SEP@3) with identical sequences.
    shared_seq = "MKNYTFRCLQMSSFANRCLQM"
    rev_fasta = tmp_path / "rev.fasta"
    rev_fasta.write_text(f">target\n{shared_seq}\n>binder\n{shared_seq}\n")
    rev_spec = tmp_path / "rev_spec.json"
    rev_spec.write_text(json.dumps({
        "sequences": [
            {"protein": {"id": "A", "sequence": shared_seq}},
            {"protein": {"id": "B", "sequence": shared_seq, "modifications": [{"ptmType": "SEP", "ptmPosition": 3}]}},
        ]
    }))

    # Without role args, identical sequences with asymmetric PTMs are rejected loudly.
    with pytest.raises(ValueError, match="Ambiguous folding spec assignment"):
        make_af3.make_af3_input(rev_fasta, "ambig", tmp_path, seed=1, spec_path=rev_spec)
    with pytest.raises(ValueError, match="Ambiguous folding spec assignment"):
        make_chai.make_chai1_input(rev_fasta, spec_path=rev_spec)

    # With roles (1 target chain, spec binder chain A), target slot A gets SEP and binder B stays plain.
    af3_out = make_af3.make_af3_input(
        rev_fasta, "disambig", tmp_path, seed=1, spec_path=rev_spec,
        n_target_chains=1, spec_binder_chains=["A"],
    )
    assert af3_out["sequences"][0]["protein"].get("modifications") == [{"ptmType": "SEP", "ptmPosition": 3}]
    assert "modifications" not in af3_out["sequences"][1]["protein"]

    chai_fasta, _, _, _ = make_chai.make_chai1_input(
        rev_fasta, spec_path=rev_spec, n_target_chains=1, spec_binder_chains=["A"],
    )
    records = chai_fasta.split(">")[1:]
    assert "MK(SEP)YTFRCLQMSSFANRCLQM" in records[0]
    assert "(SEP)" not in records[1]

    # Extended target sequence through engine builders shifts PTM/bond positions when roles separate binder.
    ext_fasta = tmp_path / "ext.fasta"
    ext_fasta.write_text(f">target\nAAAA{shared_seq}GGGG\n>binder\n{OTHER_BINDER}\n")
    ext_spec = tmp_path / "ext_spec.json"
    ext_spec.write_text(json.dumps({
        "sequences": [
            {"protein": {"id": "T", "sequence": shared_seq, "modifications": [{"ptmType": "SEP", "ptmPosition": 3}]}},
            {"protein": {"id": "B", "sequence": DESIGN_BINDER}},
            {"ligand": {"id": "L", "ccdCodes": ["NAG"]}},
        ],
        "bondedAtomPairs": [[["T", 3, "ND2"], ["L", 1, "C1"]]],
    }))
    af3_ext = make_af3.make_af3_input(
        ext_fasta, "ext", tmp_path, seed=1, spec_path=ext_spec,
        n_target_chains=1, spec_binder_chains=["B"],
    )
    assert af3_ext["sequences"][0]["protein"]["modifications"] == [{"ptmType": "SEP", "ptmPosition": 7}]
    assert af3_ext["bondedAtomPairs"] == [[["A", 7, "ND2"], ["C", 1, "C1"]]]

    # Unmatched target sequence is rejected by engine input builders.
    bad_fasta = tmp_path / "bad.fasta"
    bad_fasta.write_text(f">target\n{OTHER_BINDER}\n>binder\n{DESIGN_BINDER}\n")
    with pytest.raises(ValueError, match="did not match any protein chain"):
        make_af3.make_af3_input(
            bad_fasta, "bad", tmp_path, seed=1, spec_path=ext_spec,
            n_target_chains=1, spec_binder_chains=["B"],
        )


def test_strip_binder_chemistry_strips_detached_multisugar_glycans_and_keeps_target_shared(tmp_path):
    pytest.importorskip("biotite")
    import json
    import subprocess

    repo = Path(__file__).resolve().parents[2]
    csb_path = repo / "bin" / "refold" / "check_spec_bonds.py"
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": "MCNDT"}},
            {"protein": {"id": "B", "sequence": "GGNST"}},
            {"ligand": {"id": "E", "ccdCodes": ["NAG", "NAG"]}},
            {"ligand": {"id": "L", "ccdCodes": ["NAG"]}},
        ],
        "bondedAtomPairs": [
            [["B", 3, "ND2"], ["E", 1, "C1"]],  # sole binder link to multi-sugar glycan E
            [["E", 1, "O4"], ["E", 2, "C1"]],   # internal sugar bond inside E
            [["A", 3, "ND2"], ["L", 1, "C1"]],  # L attached to target A
            [["B", 4, "OG"], ["L", 1, "O6"]],   # L also touched binder B
        ],
    }
    spec_file = tmp_path / "spec.json"
    report_file = tmp_path / "report.json"
    spec_file.write_text(json.dumps(spec))

    res = subprocess.run(
        [
            sys.executable, str(csb_path), str(spec_file),
            "--strip-binder-chemistry", "B",
            "--on-unsupported", "drop",
            "--report", str(report_file),
        ],
        capture_output=True, text=True, check=False,
    )
    assert res.returncode == 0, res.stderr
    stripped = json.loads(spec_file.read_text())
    seq_ids = [item[next(iter(item))]["id"] for item in stripped["sequences"]]
    # Detached NAG-NAG glycan E and all its bonds are removed; shared ligand L + A-L bond remain.
    assert seq_ids == ["A", "B", "L"]
    assert stripped["bondedAtomPairs"] == [[["A", 3, "ND2"], ["L", 1, "C1"]]]

    report = json.loads(report_file.read_text())
    assert report["errors"] == []
    assert any("ok" in n for n in report["notes"])
    assert any("E" in s for s in report.get("stripped", []))


def test_exact_match_with_ptm_and_supersequence_is_accepted_and_roles_silence_warning(caplog):
    import logging

    mod = _load()
    # SSSS + TPO@2 exact-matched alongside GSSSSG must NOT raise false ambiguity.
    spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": "SSSS", "modifications": [{"ptmType": "TPO", "ptmPosition": 2}]}},
            {"protein": {"id": "B", "sequence": "GSSSSG"}},
        ]
    }
    ov = mod.build_overlay(spec, ["SSSS", "GSSSSG"])
    assert ov.chain_map == {"A": "A", "B": "B"}
    assert ov.modifications == {"A": [(2, "TPO")]}

    # When chain roles disambiguate identical target and binder sequences, no spec-order warning logs.
    shared = "MKNYTFRCLQMSSFANRCLQM"
    role_spec = {
        "sequences": [
            {"protein": {"id": "A", "sequence": shared, "modifications": [{"ptmType": "SEP", "ptmPosition": 3}]}},
            {"protein": {"id": "B", "sequence": shared}},
        ]
    }
    with caplog.at_level(logging.WARNING):
        ov_role = mod.build_overlay(
            role_spec, [shared, shared], n_target_chains=1, spec_binder_chains=["B"]
        )
    assert ov_role.modifications == {"A": [(3, "SEP")]}
    assert not any("decided by spec order" in rec.message for rec in caplog.records)


def test_author_to_label_chain_map_handles_7zkm_1fzj_and_collision(tmp_path):
    pytest.importorskip("gemmi")
    import json

    repo = Path(__file__).resolve().parents[2]
    norm_spec = importlib.util.spec_from_file_location(
        "normalize_spec_cif", repo / "bin" / "refold" / "normalize_spec_cif.py"
    )
    norm_mod = importlib.util.module_from_spec(norm_spec)
    norm_spec.loader.exec_module(norm_mod)

    cmap_7zkm = norm_mod.extract_auth_to_label_chain_map(repo / "tests" / "e2e" / "pdb_traps" / "7ZKM.cif.gz")
    assert cmap_7zkm["L"] == "A"
    assert cmap_7zkm["H"] == ["B", "F", "G"]

    cmap_1fzj = norm_mod.extract_auth_to_label_chain_map(repo / "tests" / "e2e" / "pdb_traps" / "1FZJ.cif.gz")
    assert cmap_1fzj["A"] == ["A", "E", "F", "G", "H"]
    assert cmap_1fzj["B"] == ["B", "I", "J"]
    assert cmap_1fzj["P"] == "C"
    assert cmap_1fzj["C"] == "D"

    # Author/label collision: author A -> label B (binder), author B -> label A (target with PTM).
    cif_path = tmp_path / "collision.cif"
    cif_path.write_text(
        "data_col\n"
        "_entry.id col\n"
        "loop_\n"
        "_entity.id\n"
        "_entity.type\n"
        "1 polymer\n"
        "2 polymer\n"
        "loop_\n"
        "_entity_poly.entity_id\n"
        "_entity_poly.type\n"
        "_entity_poly.pdbx_strand_id\n"
        "1 'polypeptide(L)' B\n"
        "2 'polypeptide(L)' A\n"
        "loop_\n"
        "_entity_poly_seq.entity_id\n"
        "_entity_poly_seq.num\n"
        "_entity_poly_seq.mon_id\n"
        "1 1 MET\n"
        "1 2 SEP\n"
        "1 3 ALA\n"
        "2 1 GLY\n"
        "2 2 VAL\n"
        "2 3 LEU\n"
        "loop_\n"
        "_atom_site.group_PDB\n"
        "_atom_site.id\n"
        "_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n"
        "_atom_site.label_alt_id\n"
        "_atom_site.label_comp_id\n"
        "_atom_site.label_asym_id\n"
        "_atom_site.label_entity_id\n"
        "_atom_site.label_seq_id\n"
        "_atom_site.pdbx_PDB_ins_code\n"
        "_atom_site.Cartn_x\n"
        "_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n"
        "_atom_site.occupancy\n"
        "_atom_site.B_iso_or_equiv\n"
        "_atom_site.auth_seq_id\n"
        "_atom_site.auth_asym_id\n"
        "_atom_site.pdbx_PDB_model_num\n"
        "ATOM 1 C CA . MET B 1 1 ? 0.0 0.0 0.0 1.0 20.0 1 B 1\n"
        "ATOM 2 C CA . SEP B 1 2 ? 3.8 0.0 0.0 1.0 20.0 2 B 1\n"
        "ATOM 3 C CA . ALA B 1 3 ? 7.6 0.0 0.0 1.0 20.0 3 B 1\n"
        "ATOM 4 C CA . GLY A 2 1 ? 20.0 0.0 0.0 1.0 20.0 1 A 1\n"
        "ATOM 5 C CA . VAL A 2 2 ? 23.8 0.0 0.0 1.0 20.0 2 A 1\n"
        "ATOM 6 C CA . LEU A 2 3 ? 27.6 0.0 0.0 1.0 20.0 3 A 1\n"
    )
    # Verify asymmetric auth/label (target B->A with SEP, binder A->B) collision mapping:
    collision_cif = tmp_path / "collision2.cif"
    collision_cif.write_text(
        cif_path.read_text()
        .replace("MET B 1 1", "MET A 1 1")
        .replace("SEP B 1 2", "SEP A 1 2")
        .replace("ALA B 1 3", "ALA A 1 3")
        .replace("GLY A 2 1", "GLY B 2 1")
        .replace("VAL A 2 2", "VAL B 2 2")
        .replace("LEU A 2 3", "LEU B 2 3")
    )
    out_col = tmp_path / "col_norm.cif"
    norm_mod.normalize_spec_cif(collision_cif, out_col)
    col_map = norm_mod.extract_auth_to_label_chain_map(out_col)
    assert col_map["B"] == "A"
    assert col_map["A"] == "B"

    make_af3 = _load_bin_fold("make_af3_input")
    pair_fa = tmp_path / "pair.fasta"
    pair_fa.write_text(">target\nMSA\n>binder\nQQQ\n")
    # Spec has label_asym_id A (target MSA with SEP) and B (binder GVL).
    spec_file = tmp_path / "spec.json"
    spec_file.write_text(json.dumps({
        "sequences": [
            {"protein": {"id": "A", "sequence": "MXA", "modifications": [{"ptmType": "SEP", "ptmPosition": 2}]}},
            {"protein": {"id": "B", "sequence": "GVL"}},
        ]
    }))
    # Using raw author binder "A" without mapping falsely blames target spec chain "B"? No, it marks "A" as binder and "B" as unmatched target!
    with pytest.raises(ValueError, match="did not match any protein chain"):
        make_af3.make_af3_input(
            pair_fa, "col", tmp_path, seed=1, spec_path=spec_file,
            n_target_chains=1, spec_binder_chains=["A"],
        )
    # Using col_map["A"] == "B" cleanly matches target spec A -> MSA with SEP!
    af3_ok = make_af3.make_af3_input(
        pair_fa, "col", tmp_path, seed=1, spec_path=spec_file,
        n_target_chains=1, spec_binder_chains=[col_map["A"]],
    )
    assert af3_ok["sequences"][0]["protein"]["modifications"] == [{"ptmType": "SEP", "ptmPosition": 2}]


def test_protenix_gates_smiles_bonds_on_unsupported(tmp_path):
    import json

    make_protenix = _load_bin_fold("make_protenix_input")
    fasta = tmp_path / "pair.fasta"
    fasta.write_text(f">t\n{TARGET_1}\n>b\n{OTHER_BINDER}\n")
    spec_file = tmp_path / "spec.json"
    spec_file.write_text(json.dumps({
        "sequences": [
            {"protein": {"id": "A", "sequence": TARGET_1}},
            {"ligand": {"id": "L", "smiles": "CCO"}},
        ],
        "bondedAtomPairs": [[["A", 3, "ND2"], ["L", 1, "C1"]]],
    }))
    with pytest.raises(ValueError, match="SMILES"):
        make_protenix.make_protenix_input(
            fasta, "x", out_dir=tmp_path, spec_path=spec_file, on_unsupported="error"
        )
    out = make_protenix.make_protenix_input(
        fasta, "x", out_dir=tmp_path, spec_path=spec_file, on_unsupported="drop"
    )
    assert "covalent_bonds" not in out
    assert any("ligand" in entry for entry in out["sequences"])


def test_malformed_ligand_gated_across_builders(tmp_path):
    import json

    fasta = tmp_path / "pair.fasta"
    fasta.write_text(f">t\n{TARGET_1}\n>b\n{OTHER_BINDER}\n")
    spec_file = tmp_path / "bad_lig.json"
    spec_file.write_text(json.dumps({
        "sequences": [
            {"protein": {"id": "A", "sequence": TARGET_1}},
            {"ligand": {"id": "L"}},
        ]
    }))
    make_boltz = _load_bin_fold("make_boltz_complex_yaml")
    make_of3 = _load_bin_fold("make_openfold3_input")
    make_protenix = _load_bin_fold("make_protenix_input")
    make_rf3 = _load_bin_fold("make_rf3_fold_spec")
    make_af3 = _load_bin_fold("make_af3_input")

    calls = [
        ("boltz", lambda mode: make_boltz.make_boltz_complex_yaml(fasta, spec_path=spec_file, on_unsupported=mode)),
        ("openfold3", lambda mode: make_of3.make_openfold3_input(fasta, "x", out_dir=tmp_path, spec_path=spec_file, on_unsupported=mode)),
        ("protenix", lambda mode: make_protenix.make_protenix_input(fasta, "x", out_dir=tmp_path, spec_path=spec_file, on_unsupported=mode)),
        ("rf3", lambda mode: make_rf3.make_rf3_fold_spec(fasta, "x", out_dir=tmp_path, spec_path=spec_file, on_unsupported=mode)),
        ("af3", lambda mode: make_af3.make_af3_input(fasta, "x", out_dir=tmp_path, seed=1, spec_path=spec_file, on_unsupported=mode)),
    ]
    for name, fn in calls:
        with pytest.raises(ValueError, match="neither ccdCodes nor smiles"):
            fn("error")
        res = fn("drop")
        assert res is not None, name


def test_prepare_inputs_uses_spec_chain_map_for_non_protein_target(tmp_path, monkeypatch):
    import json

    prepare_spec = importlib.util.spec_from_file_location(
        "prepare_inputs_cm",
        Path(__file__).resolve().parents[2] / "bin" / "refold" / "prepare_inputs.py",
    )
    prepare = importlib.util.module_from_spec(prepare_spec)
    prepare_spec.loader.exec_module(prepare)

    d_dir = tmp_path / "designs"
    d_dir.mkdir()
    (d_dir / "d0.pdb").write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 50.00           C\n"
        "ATOM      2  CA  GLY B   1       5.000   0.000   0.000  1.00 50.00           C\n"
        "HETATM    3 ZN    ZN Z   1      10.000   0.000   0.000  1.00 50.00          ZN\n"
        "END\n"
    )
    # Spec uses label_asym_id "Q" for the ligand whose author chain ID is "Z".
    spec_file = tmp_path / "spec.json"
    spec_file.write_text(json.dumps({
        "sequences": [
            {"protein": {"id": "A", "sequence": "A"}},
            {"protein": {"id": "B", "sequence": "G"}},
            {"ligand": {"id": "Q", "ccdCodes": ["ZN"]}},
        ]
    }))
    chain_map = tmp_path / "chain_map.json"
    chain_map.write_text(json.dumps({"A": "A", "B": "B", "Z": "Q"}))

    run_dir = tmp_path / "run"
    run_dir.mkdir()
    monkeypatch.chdir(run_dir)
    monkeypatch.setattr(
        "sys.argv",
        [
            "x", str(d_dir),
            "--binder-chain", "B",
            "--target-chain", "A,Z",
            "--spec", str(spec_file),
            "--spec-chain-map", str(chain_map),
            "--entities-missing-from", "",
            "--on-unsupported", "error",
        ],
    )
    assert prepare.main() == 0
    assert (run_dir / "dropped_chains.txt").read_text().strip() == ""
