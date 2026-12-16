#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
# ]
# ///

"""Verify outputs from the 6XNG glycosylated 3-chain target e2e run."""

import argparse
import sys
import unittest
from pathlib import Path
from typing import List

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from e2e_checks import chain_summary, check_spec_dir, closest_atom_distance, load_tsv


class Verify6XngGlycoE2E(unittest.TestCase):
    outdir: Path
    engines: List[str]

    def _method_dir(self) -> Path:
        return self.outdir / "rfd4_proteina"

    def test_refold_spec_and_inherited_bonds(self) -> None:
        spec, bonds, drops, bond_check, dropped_txt = check_spec_dir(self._method_dir() / "refold" / "input")
        if "openfold3" in self.engines:
            self.assertTrue(dropped_txt, "Expected dropped_chains.txt to record openfold3 glycan drop")
        else:
            self.assertEqual(dropped_txt, "")
        self.assertEqual(drops.get("dropped"), [])
        self.assertEqual(bond_check.get("errors"), [])

        proteins = {
            entry["protein"]["id"]: len(entry["protein"]["sequence"])
            for entry in spec["sequences"]
            if "protein" in entry
        }
        self.assertEqual(proteins.get("A"), 175)
        self.assertEqual(proteins.get("C"), 113)
        self.assertEqual(proteins.get("D"), 111)
        self.assertTrue(70 <= proteins.get("B", 0) <= 110, proteins)

        ligands = [entry["ligand"] for entry in spec["sequences"] if "ligand" in entry]
        self.assertIn({"ccdCodes": ["NAG", "NAG"], "id": ["E", "F"]}, ligands)
        self.assertIn({"ccdCodes": ["NAG", "NAG", "BMA"], "id": "G"}, ligands)
        self.assertIn({"ccdCodes": ["V8P"], "id": "I"}, ligands)
        self.assertEqual(len(spec.get("bondedAtomPairs", [])), 7)

        inherited = [(tuple(b["mapped_atom1"]), tuple(b["mapped_atom2"])) for b in bonds.get("inherited_bonds", [])]
        self.assertEqual(
            set(inherited),
            {
                (("A", 15, "ND2"), ("E", 1, "C1")),
                (("A", 37, "ND2"), ("F", 1, "C1")),
                (("A", 160, "ND2"), ("G", 1, "C1")),
            },
        )

    def test_predicted_cifs_chains_and_glycan_bonds(self) -> None:
        # predictions/complex holds the co-folded target+binder; the binder folded
        # on its own goes to predictions/monomer. Globbing every CIF here rather
        # than the target_and ones is deliberate: a monomer leaking into this
        # directory then fails the chain assertions below.
        pred_dir = self._method_dir() / "refold" / "predictions" / "complex"
        all_cifs = sorted(pred_dir.glob("*.cif"))
        self.assertTrue(all_cifs, f"No predicted complex CIFs in {pred_dir}")

        for engine in self.engines:
            engine_cifs = [
                p for p in all_cifs
                if p.name.startswith(f"{engine}_") and (
                    engine != "esmfold2" or not p.name.startswith("esmfold2_fast_")
                )
            ]
            self.assertTrue(engine_cifs, f"Missing predicted complex CIFs for {engine}")
            for cif_path in engine_cifs:
                summary = chain_summary(cif_path)
                self.assertEqual(summary["A"][0], 175, cif_path.name)
                self.assertEqual(summary["B"][0], 113, cif_path.name)
                self.assertEqual(summary["C"][0], 111, cif_path.name)
                self.assertTrue(70 <= summary["D"][0] <= 110, cif_path.name)
                if engine == "openfold3":
                    self.assertEqual(len(summary), 5, f"{cif_path.name}: {summary}")
                    lig_chains = [cid for cid in summary if cid not in ("A", "B", "C", "D")]
                    self.assertEqual(len(lig_chains), 1, f"{cif_path.name}: {summary}")
                    self.assertEqual(summary[lig_chains[0]][1], ["V8P"], cif_path.name)
                    for _, rnames in summary.values():
                        self.assertNotIn("NAG", rnames, cif_path.name)
                        self.assertNotIn("BMA", rnames, cif_path.name)
                    continue
                self.assertEqual(summary["E"][1], ["NAG", "NAG"], cif_path.name)
                self.assertEqual(summary["F"][1], ["NAG", "NAG"], cif_path.name)
                self.assertEqual(summary["G"][1], ["NAG", "NAG", "BMA"], cif_path.name)
                self.assertEqual(summary["H"][1], ["V8P"], cif_path.name)

                for gly_chain, asn_num in (("E", 15), ("F", 37), ("G", 160)):
                    dist = closest_atom_distance(
                        cif_path, "A", "ASN", "ND2", gly_chain, "NAG", "C1", resnum1=asn_num
                    )
                    self.assertTrue(1.1 <= dist <= 1.8, f"{cif_path.name} A:ASN{asn_num}-{gly_chain}: {dist:.3f} A")

                for gly_chain, sugar2 in (("E", "NAG"), ("F", "NAG"), ("G", "BMA")):
                    if gly_chain == "G":
                        d1 = closest_atom_distance(cif_path, "G", "NAG", "O4", "G", "NAG", "C1", resnum1=1, resnum2=2)
                        d2 = closest_atom_distance(cif_path, "G", "NAG", "O4", "G", "BMA", "C1", resnum1=2, resnum2=3)
                        for dist in (d1, d2):
                            self.assertTrue(1.2 <= dist <= 1.7, f"{cif_path.name} G intra-glycan: {dist:.3f} A")
                    else:
                        dist = closest_atom_distance(
                            cif_path, gly_chain, "NAG", "O4", gly_chain, sugar2, "C1", resnum1=1, resnum2=2
                        )
                        self.assertTrue(1.2 <= dist <= 1.7, f"{cif_path.name} {gly_chain} intra-glycan: {dist:.3f} A")

    def test_score_tables(self) -> None:
        sample_rows = load_tsv(self._method_dir() / "refold" / "refold_sample_scores.tsv")
        self.assertTrue(sample_rows)
        self.assertEqual({r["tool"] for r in sample_rows}, set(self.engines))
        for row in sample_rows:
            expected_ignored = "" if row["tool"] == "openfold3" else "BMAx1"
            self.assertEqual(row["interface_ignored_residues"], expected_ignored, row)
            self.assertTrue(row["iptm_binder"], f"Empty iptm_binder in {row}")
            float(row["interface_dG"])
            self.assertTrue(row["interface_residues"], row)
            for tok in row["interface_residues"].split(","):
                self.assertTrue(tok.startswith("D"), f"Unexpected binder chain token {tok} in {row}")

        combined_rows = load_tsv(self._method_dir() / "combined_scores.tsv")
        self.assertTrue(combined_rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify 6XNG glycosylated e2e outputs.")
    parser.add_argument("outdir", type=Path, help="Published results directory.")
    parser.add_argument(
        "--engines",
        default="esmfold2,esmfold2_fast,af3,protenix,openfold3",
        help="Comma-separated refold engines expected in predictions and scores.",
    )
    args = parser.parse_args()

    Verify6XngGlycoE2E.outdir = args.outdir
    Verify6XngGlycoE2E.engines = [e.strip() for e in args.engines.split(",") if e.strip()]

    suite = unittest.defaultTestLoader.loadTestsFromTestCase(Verify6XngGlycoE2E)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    sys.exit(0 if result.wasSuccessful() else 1)


if __name__ == "__main__":
    main()
