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
    chain_summary,
    filter_engine_cifs,
    load_tsv,
    parse_finite_float,
)

DNA_RESNAMES = frozenset({"DA", "DC", "DG", "DT"})

CASE_SPECS: Dict[str, Dict[str, object]] = {
    "6gsg": {
        "protein_lengths": {"A": 383},
        "ptms": ["SEP"],
        "min_bonds": 13,
        "has_dna": False,
        "ligands_present": ["CU", "RCO"],
        "glycan_markers": {"BMA": 1, "NAG": 4, "MAN": 5},
    },
    "7zkm": {
        "protein_lengths": {"A": 259, "B": 36},
        "ptms": [],
        "min_bonds": 12,
        "has_dna": True,
        "ligands_present": ["0G6", "NA", "JL0", "JKR", "K"],
        "glycan_markers": {"NAG": 2},
    },
    "1fzj": {
        "protein_lengths": {"A": 274, "B": 99, "C": 8},
        "ptms": ["CSO"],
        "min_bonds": 7,
        "has_dna": False,
        "ligands_present": [],
        "glycan_markers": {"FUL": 1, "NAG": 3},
    },
}


def _spec_items(spec: dict) -> List[Tuple[str, dict]]:
    return [next(iter(item.items())) for item in spec.get("sequences", [])]


class VerifyPdbTrapsE2E(unittest.TestCase):
    outdir: Path
    case: str
    engines: List[str]

    def _root_dir(self) -> Path:
        return self.outdir / "fold"

    def test_spec_and_bond_check(self) -> None:
        cfg = CASE_SPECS[self.case]
        in_dir = self._root_dir() / "input"
        spec = json.loads((in_dir / "fold_spec.json").read_text())
        bond_check = json.loads((in_dir / "fold_spec_bond_check.json").read_text())
        drops = json.loads((in_dir / "fold_spec_drops.json").read_text())
        self.assertEqual(bond_check.get("errors"), [])
        self.assertEqual(drops.get("dropped"), [])
        self.assertGreaterEqual(len(spec.get("bondedAtomPairs", [])), cfg["min_bonds"])

        items = _spec_items(spec)
        prot_lengths = sorted(len(ent["sequence"]) for kind, ent in items if kind == "protein")
        self.assertEqual(prot_lengths, sorted(cfg["protein_lengths"].values()))

        ptm_types = [
            mod.get("ptmType")
            for kind, ent in items
            if kind == "protein"
            for mod in (ent.get("modifications") or [])
        ]
        for expected_ptm in cfg["ptms"]:
            self.assertIn(expected_ptm, ptm_types, spec)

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

    def test_predicted_cifs_and_entities(self) -> None:
        cfg = CASE_SPECS[self.case]
        prot_lengths: Dict[str, int] = cfg["protein_lengths"]
        prot_chains = set(prot_lengths)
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

                non_prot = {c: v for c, v in summary.items() if c not in prot_chains}
                all_nonpoly = [r for _, (_, rnames) in non_prot.items() for r in rnames]

                if cfg["has_dna"]:
                    dna_sub = [
                        (c, n) for c, (n, rnames) in non_prot.items()
                        if any(r in DNA_RESNAMES for r in rnames)
                    ]
                    self.assertEqual(len(dna_sub), 2, f"{cif_path.name} DNA chains: {non_prot}")
                    self.assertEqual(sum(n for _, n in dna_sub), 30, f"{cif_path.name} DNA total")

                if engine == "openfold3":
                    # Multi-CCD glycans are dropped on OpenFold3 while single-CCD ligands stay.
                    if self.case == "6gsg":
                        self.assertEqual(all_nonpoly.count("BMA"), 0, cif_path.name)
                        self.assertGreaterEqual(all_nonpoly.count("CU"), 2, cif_path.name)
                    elif self.case == "7zkm":
                        self.assertEqual(all_nonpoly.count("NAG"), 0, cif_path.name)
                        self.assertGreaterEqual(all_nonpoly.count("NA"), 1, cif_path.name)
                else:
                    for ccd, min_cnt in cfg["glycan_markers"].items():
                        self.assertGreaterEqual(
                            all_nonpoly.count(ccd),
                            min_cnt,
                            f"{cif_path.name} ({engine}) expected >={min_cnt} {ccd}, got {all_nonpoly.count(ccd)}",
                        )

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
