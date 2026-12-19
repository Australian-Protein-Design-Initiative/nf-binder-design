#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
# ]
# ///

"""Verify outputs from --method fold on real-PDB trap targets (6GSG, 7ZKM, 1FZJ)."""

import argparse
import json
import sys
import unittest
from pathlib import Path
from typing import Dict, List, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from e2e_checks import (
    assert_chain_entity_classes,
    chain_summary,
    closest_atom_distance,
    closest_atom_distance_any_chain,
    filter_engine_cifs,
    load_tsv,
    parse_finite_float,
    residue_name_at,
)

DNA_RESNAMES = frozenset({"DA", "DC", "DG", "DT"})

CASE_SPECS: Dict[str, Dict[str, object]] = {
    "6gsg": {
        "protein_lengths": {"A": 383},
        "ptms": [("A", 13, "SEP")],
        "expected_bonds": (
            (("A", 47, "SG"), ("A", 379, "SG")),
            (("A", 75, "SG"), ("A", 134, "SG")),
            (("A", 198, "SG"), ("A", 236, "SG")),
            (("A", 14, "OG1"), ("E", 1, "C1")),
            (("A", 30, "ND2"), ("F", 1, "C1")),
            (("A", 104, "ND2"), ("B", 1, "C1")),
            (("A", 348, "ND2"), ("G", 1, "C1")),
            (("B", 1, "O4"), ("B", 2, "C1")),
            (("B", 2, "O4"), ("B", 3, "C1")),
            (("B", 3, "O6"), ("B", 4, "C1")),
            (("B", 3, "O3"), ("B", 7, "C1")),
            (("B", 4, "O3"), ("B", 5, "C1")),
            (("B", 4, "O6"), ("B", 6, "C1")),
        ),
        "has_dna": False,
        "ligands_present": ["CU", "RCO"],
    },
    "7zkm": {
        "protein_lengths": {"A": 259, "B": 36},
        "ptms": [],
        "expected_bonds": (
            (("A", 9, "SG"), ("B", 119, "SG")),
            (("B", 28, "SG"), ("B", 44, "SG")),
            (("B", 173, "SG"), ("B", 187, "SG")),
            (("B", 201, "SG"), ("B", 231, "SG")),
            (("B", 43, "NE2"), ("F", 1, "C3")),
            (("B", 53, "ND2"), ("E", 1, "C1")),
            (("B", 205, "OG"), ("F", 1, "C2")),
            (("C", 1, "P"), ("H", 1, "O18")),
            (("C", 15, "O3'"), ("I", 1, "P1")),
            (("D", 1, "P"), ("K", 1, "O18")),
            (("D", 15, "O3'"), ("L", 1, "P1")),
            (("E", 1, "O4"), ("E", 2, "C1")),
        ),
        "has_dna": True,
        "ligands_present": ["0G6", "NA", "JL0", "JKR", "K"],
    },
    "1fzj": {
        "protein_lengths": {"A": 274, "B": 99, "C": 8},
        "ptms": [("A", 121, "CSO")],
        "expected_bonds": (
            (("A", 101, "SG"), ("A", 164, "SG")),
            (("A", 203, "SG"), ("A", 259, "SG")),
            (("B", 25, "SG"), ("B", 80, "SG")),
            (("A", 86, "ND2"), ("E", 1, "C1")),
            (("A", 176, "ND2"), ("D", 1, "C1")),
            (("D", 1, "O4"), ("D", 2, "C1")),
            (("D", 1, "O6"), ("D", 3, "C1")),
        ),
        "has_dna": False,
        "ligands_present": [],
    },
}


def _canonical_bond(pair: list) -> Tuple[Tuple[str, int, str], Tuple[str, int, str]]:
    a, b = (str(pair[0][0]), int(pair[0][1]), str(pair[0][2])), (str(pair[1][0]), int(pair[1][1]), str(pair[1][2]))
    return (a, b) if a <= b else (b, a)


def _spec_items(spec: dict) -> List[Tuple[str, dict]]:
    return [next(iter(item.items())) for item in spec.get("sequences", [])]


class VerifyPdbTrapsE2E(unittest.TestCase):
    outdir: Path
    case: str
    engines: List[str]

    def _root_dir(self) -> Path:
        return self.outdir / "fold"

    def test_entity_report(self) -> None:
        rows = load_tsv(self._root_dir() / "entity_report.tsv")
        self.assertCountEqual([row["engine"] for row in rows], self.engines)
        for row in rows:
            dropped = set(filter(None, row["dropped_chains"].split(",")))
            features = set(filter(None, row["dropped_features"].split(",")))
            self.assertEqual(row["status"], "partial" if dropped or features else "full", row)
            if row["engine"] == "openfold3":
                # These are spec labels. In 7ZKM author H is a protein, label H a ligand.
                expected = {"6gsg": "BEFG", "7zkm": "EFHIKL", "1fzj": "DE"}
                self.assertEqual(dropped, set(expected[self.case]), row)
            elif row["engine"] == "chai1" and self.case == "7zkm":
                self.assertFalse(dropped.intersection({"C", "D"}), row)
                self.assertTrue({"C:1-H:1", "C:15-I:1", "D:1-K:1", "D:15-L:1"} <= features, row)
            elif row["engine"] not in ("af2", "af2_mono", "chai1"):
                self.assertEqual(row["status"], "full", row)

    def test_spec_and_bond_check(self) -> None:
        cfg = CASE_SPECS[self.case]
        in_dir = self._root_dir() / "input"
        spec = json.loads((in_dir / "fold_spec.json").read_text())
        bond_check = json.loads((in_dir / "fold_spec_bond_check.json").read_text())
        drops = json.loads((in_dir / "fold_spec_drops.json").read_text())
        self.assertEqual(bond_check.get("errors"), [])
        self.assertEqual(drops.get("dropped"), [])
        observed_bonds = {_canonical_bond(b) for b in spec.get("bondedAtomPairs", [])}
        expected_bonds = {_canonical_bond(list(b)) for b in cfg["expected_bonds"]}
        self.assertEqual(observed_bonds, expected_bonds, spec.get("bondedAtomPairs"))

        items = _spec_items(spec)
        prot_lengths = sorted(len(ent["sequence"]) for kind, ent in items if kind == "protein")
        self.assertEqual(prot_lengths, sorted(cfg["protein_lengths"].values()))

        observed_ptms = {
            (cid, int(mod["ptmPosition"]), mod.get("ptmType"))
            for kind, ent in items
            if kind == "protein"
            for cid in (ent["id"] if isinstance(ent["id"], list) else [ent["id"]])
            for mod in (ent.get("modifications") or [])
        }
        self.assertEqual(observed_ptms, set(cfg["ptms"]), spec)

        dna_chains = [
            cid
            for kind, ent in items
            if kind == "dna"
            for cid in (ent["id"] if isinstance(ent["id"], list) else [ent["id"]])
        ]
        if cfg["has_dna"]:
            self.assertEqual(len(dna_chains), 2, spec)
        else:
            self.assertEqual(dna_chains, [], spec)

        spec_ccds = {
            ccd
            for kind, ent in items
            if kind == "ligand"
            for ccd in (ent.get("ccdCodes") or [])
        }
        for ccd in cfg["ligands_present"]:
            self.assertIn(ccd, spec_ccds, spec_ccds)

    def _check_6gsg_cif(self, cif_path: Path, engine: str, summary: dict) -> None:
        if engine == "openfold3":
            self.assertEqual(set(summary), {"A", "C", "D", "H", "I"}, f"{cif_path.name}: {summary}")
            self.assertEqual(summary["C"][1], ["CU"])
            self.assertEqual(summary["D"][1], ["CU"])
            self.assertEqual(summary["H"][1], ["RCO"])
            self.assertEqual(summary["I"][1], ["PEO"])
            assert_chain_entity_classes(
                self, cif_path, engine, protein_chains=("A",), nonpolymer_chains=("C", "D", "H", "I")
            )
        elif engine == "rf3":
            self.assertEqual(set(summary), set("ABCDEFGHIJKLMNO"), f"{cif_path.name}: {summary}")
            for cid, resname in (
                ("B", "NAG"), ("C", "NAG"), ("D", "BMA"),
                ("E", "MAN"), ("F", "MAN"), ("G", "MAN"), ("H", "MAN"),
                ("I", "CU"), ("J", "CU"), ("K", "MAN"),
                ("L", "NAG"), ("M", "NAG"), ("N", "RCO"), ("O", "PEO"),
            ):
                self.assertEqual(summary[cid][1], [resname], f"{cif_path.name} chain {cid}")
        else:
            self.assertEqual(set(summary), set("ABCDEFGHI"), f"{cif_path.name}: {summary}")
            self.assertEqual(
                summary["B"][1], ["NAG", "NAG", "BMA", "MAN", "MAN", "MAN", "MAN"], cif_path.name
            )
            self.assertEqual(summary["C"][1], ["CU"])
            self.assertEqual(summary["D"][1], ["CU"])
            self.assertEqual(summary["E"][1], ["MAN"])
            self.assertEqual(summary["F"][1], ["NAG"])
            self.assertEqual(summary["G"][1], ["NAG"])
            self.assertEqual(summary["H"][1], ["RCO"])
            self.assertEqual(summary["I"][1], ["PEO"])
            assert_chain_entity_classes(
                self,
                cif_path,
                engine,
                protein_chains=("A",),
                branched_chains=("B",),
                nonpolymer_chains=("C", "D", "E", "F", "G", "H", "I"),
            )

        for r1, r2 in ((47, 379), (75, 134), (198, 236)):
            d = closest_atom_distance(cif_path, "A", "CYS", "SG", "A", "CYS", "SG", resnum1=r1, resnum2=r2)
            self.assertTrue(1.3 <= d <= 2.4, f"{cif_path.name} disulphide {r1}-{r2}: {d:.3f} A")
        if engine != "openfold3":
            d_oman = closest_atom_distance_any_chain(
                cif_path, "A", "THR", "OG1", "MAN", "C1", resnum1=14, exclude_chains2=("A",)
            )
            self.assertTrue(1.1 <= d_oman <= 1.8, f"{cif_path.name} A:THR14-MAN: {d_oman:.3f} A")
            d_n104 = closest_atom_distance_any_chain(
                cif_path, "A", "ASN", "ND2", "NAG", "C1", resnum1=104, exclude_chains2=("A",)
            )
            self.assertTrue(1.1 <= d_n104 <= 1.8, f"{cif_path.name} A:ASN104-NAG: {d_n104:.3f} A")

    def _check_7zkm_cif(self, cif_path: Path, engine: str, summary: dict) -> None:
        self.assertEqual(summary["C"][0], 15, cif_path.name)
        self.assertEqual(summary["D"][0], 15, cif_path.name)
        self.assertTrue(set(summary["C"][1]).issubset(DNA_RESNAMES), cif_path.name)
        self.assertTrue(set(summary["D"][1]).issubset(DNA_RESNAMES), cif_path.name)

        if engine == "openfold3":
            self.assertEqual(set(summary), {"A", "B", "C", "D", "G", "L", "M"}, f"{cif_path.name}: {summary}")
            self.assertEqual(summary["G"][1], ["NA"])
            self.assertEqual(summary["L"][1], ["K"])
            self.assertEqual(summary["M"][1], ["K"])
            assert_chain_entity_classes(
                self, cif_path, engine, protein_chains=("A", "B"), dna_chains=("C", "D"), nonpolymer_chains=("G", "L", "M")
            )
        elif engine == "rf3":
            self.assertEqual(set(summary), set("ABCDEFGHIJKLMN"), f"{cif_path.name}: {summary}")
            for cid, resname in (
                ("E", "NAG"), ("F", "NAG"), ("G", "0G6"), ("H", "NA"),
                ("I", "JL0"), ("J", "JL0"), ("K", "JKR"), ("L", "JKR"), ("M", "K"), ("N", "K"),
            ):
                self.assertEqual(summary[cid][1], [resname], f"{cif_path.name} chain {cid}")
        else:
            self.assertEqual(set(summary), set("ABCDEFGHIJKLM"), f"{cif_path.name}: {summary}")
            self.assertEqual(summary["E"][1], ["NAG", "NAG"])
            self.assertEqual(summary["F"][1], ["0G6"])
            self.assertEqual(summary["G"][1], ["NA"])
            self.assertEqual(summary["H"][1], ["JL0"])
            self.assertEqual(summary["I"][1], ["JL0"])
            self.assertEqual(summary["J"][1], ["JKR"])
            self.assertEqual(summary["K"][1], ["JKR"])
            self.assertEqual(summary["L"][1], ["K"])
            self.assertEqual(summary["M"][1], ["K"])
            assert_chain_entity_classes(
                self,
                cif_path,
                engine,
                protein_chains=("A", "B"),
                dna_chains=("C", "D"),
                branched_chains=("E",),
                nonpolymer_chains=("F", "G", "H", "I", "J", "K", "L", "M"),
            )

        d_ab = closest_atom_distance(cif_path, "A", "CYS", "SG", "B", "CYS", "SG", resnum1=119, resnum2=9)
        self.assertTrue(1.3 <= d_ab <= 2.3, f"{cif_path.name} A:119-B:9 SS: {d_ab:.3f} A")
        if engine != "openfold3":
            for r1, res1, atom1, ccd2, atom2 in (
                (53, "ASN", "ND2", "NAG", "C1"),
                (43, "HIS", "NE2", "0G6", "C3"),
                (205, "SER", "OG", "0G6", "C2"),
            ):
                d = closest_atom_distance_any_chain(
                    cif_path, "A", res1, atom1, ccd2, atom2, resnum1=r1, exclude_chains2=("A", "B", "C", "D")
                )
                self.assertTrue(1.1 <= d <= 1.8, f"{cif_path.name} A:{res1}{r1}-{ccd2}: {d:.3f} A")
        if engine in ("af3", "boltz", "protenix", "rf3"):
            d_dna = closest_atom_distance_any_chain(
                cif_path, "C", "DG", "P", "JL0", "O18", resnum1=1, exclude_chains2=("A", "B", "C", "D")
            )
            self.assertTrue(1.1 <= d_dna <= 2.5, f"{cif_path.name} C:1-JL0: {d_dna:.3f} A")

    def _check_1fzj_cif(self, cif_path: Path, engine: str, summary: dict) -> None:
        self.assertEqual(set(summary), set("ABCDE"), f"{cif_path.name}: {summary}")
        self.assertEqual(
            summary["C"][1], ["ARG", "GLY", "TYR", "VAL", "TYR", "GLN", "GLY", "LEU"], cif_path.name
        )
        self.assertEqual(summary["D"][1], ["NAG", "NAG", "FUL"], cif_path.name)
        self.assertEqual(summary["E"][1], ["NAG"], cif_path.name)
        assert_chain_entity_classes(
            self,
            cif_path,
            engine,
            protein_chains=("A", "B", "C"),
            branched_chains=("D",),
            nonpolymer_chains=("E",),
        )
        for ch_id, r1, r2 in (("A", 101, 164), ("A", 203, 259), ("B", 25, 80)):
            d = closest_atom_distance(cif_path, ch_id, "CYS", "SG", ch_id, "CYS", "SG", resnum1=r1, resnum2=r2)
            self.assertTrue(1.3 <= d <= 2.3, f"{cif_path.name} {ch_id}:{r1}-{r2} SS: {d:.3f} A")
        for r1 in (86, 176):
            d = closest_atom_distance_any_chain(
                cif_path, "A", "ASN", "ND2", "NAG", "C1", resnum1=r1, exclude_chains2=("A", "B", "C")
            )
            self.assertTrue(1.1 <= d <= 1.8, f"{cif_path.name} A:ASN{r1}-NAG: {d:.3f} A")

    def test_predicted_cifs_and_entities(self) -> None:
        cfg = CASE_SPECS[self.case]
        prot_lengths: Dict[str, int] = cfg["protein_lengths"]
        pred_dir = self._root_dir() / "predictions"
        all_cifs = sorted(pred_dir.glob("*.cif"))
        self.assertTrue(all_cifs, f"No predicted CIFs in {pred_dir}")

        for engine in self.engines:
            engine_cifs = filter_engine_cifs(all_cifs, engine)
            self.assertTrue(engine_cifs, f"Missing predicted CIFs for {engine}")
            for cif_path in engine_cifs:
                summary = chain_summary(cif_path)
                for cid, expected_len in prot_lengths.items():
                    self.assertIn(cid, summary, f"{cif_path.name}: {summary}")
                    self.assertEqual(summary[cid][0], expected_len, f"{cif_path.name} chain {cid}")
                for cid, pos, resname in cfg["ptms"]:
                    self.assertEqual(
                        residue_name_at(cif_path, cid, pos),
                        resname,
                        f"{cif_path.name} ({engine}) expected {resname} at {cid}:{pos}",
                    )
                if self.case == "6gsg":
                    self._check_6gsg_cif(cif_path, engine, summary)
                elif self.case == "7zkm":
                    self._check_7zkm_cif(cif_path, engine, summary)
                else:
                    self._check_1fzj_cif(cif_path, engine, summary)

    def test_score_tables(self) -> None:
        rows = load_tsv(self._root_dir() / "fold_scores.tsv")
        self.assertTrue(rows, "Empty fold_scores.tsv")
        self.assertEqual({r["tool"] for r in rows}, set(self.engines))
        for row in rows:
            tool = row["tool"]
            self.assertTrue(row.get("seed"), f"Empty seed in {row}")
            for col in ("ptm", "plddt"):
                val = parse_finite_float(row.get(col, ""), f"{tool}.{col}")
                self.assertTrue(0.0 <= val <= 1.0, f"{tool}.{col}={val}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify pdb_traps --method fold e2e outputs.")
    parser.add_argument("outdir", type=Path, help="Published results directory.")
    parser.add_argument("--case", required=True, choices=sorted(CASE_SPECS))
    parser.add_argument("--engines", required=True, help="Comma-separated engine names expected.")
    args = parser.parse_args()

    VerifyPdbTrapsE2E.outdir = args.outdir
    VerifyPdbTrapsE2E.case = args.case
    VerifyPdbTrapsE2E.engines = [e.strip() for e in args.engines.split(",") if e.strip()]

    suite = unittest.defaultTestLoader.loadTestsFromTestCase(VerifyPdbTrapsE2E)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    sys.exit(0 if result.wasSuccessful() else 1)


if __name__ == "__main__":
    main()
