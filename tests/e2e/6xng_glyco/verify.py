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
from e2e_checks import (
    ENGINES_WITH_IPTM_BINDER,
    assert_chain_entity_classes,
    assert_refold_sample_identity,
    chain_summary,
    check_spec_dir,
    closest_atom_distance,
    closest_atom_distance_any_chain,
    count_close_atom_pairs,
    filter_engine_cifs,
    load_tsv,
    parse_finite_float,
)


class Verify6XngGlycoE2E(unittest.TestCase):
    outdir: Path
    engines: List[str]

    def _method_dir(self) -> Path:
        return self.outdir / "rfd4_proteina"

    def test_refold_spec_and_inherited_bonds(self) -> None:
        spec, bonds, drops, bond_check, dropped_txt = check_spec_dir(self._method_dir() / "refold" / "input")
        if "openfold3" in self.engines or "af2" in self.engines or "af2_mono" in self.engines:
            dropped_chains = {line.strip() for line in dropped_txt.splitlines() if line.strip()}
            self.assertTrue(dropped_chains, "Expected dropped_chains.txt to record engine entity drop")
            if "openfold3" in self.engines:
                for gly_chain in ("E", "F", "G"):
                    self.assertIn(gly_chain, dropped_chains, f"Expected {gly_chain} in dropped_chains.txt: {dropped_txt}")
                # OpenFold3 retains V8P (chain I); only multi-CCD glycans E,F,G are dropped.
                if "af2" not in self.engines and "af2_mono" not in self.engines:
                    self.assertNotIn("I", dropped_chains, dropped_txt)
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
        pred_dir = self._method_dir() / "refold" / "predictions" / "complex"
        all_cifs = sorted(pred_dir.glob("*.cif"))
        self.assertTrue(all_cifs, f"No predicted complex CIFs in {pred_dir}")

        for engine in self.engines:
            engine_cifs = filter_engine_cifs(all_cifs, engine)
            self.assertTrue(engine_cifs, f"Missing predicted complex CIFs for {engine}")
            for cif_path in engine_cifs:
                summary = chain_summary(cif_path)
                self.assertEqual(summary["A"][0], 175, cif_path.name)
                self.assertEqual(summary["B"][0], 113, cif_path.name)
                self.assertEqual(summary["C"][0], 111, cif_path.name)
                self.assertTrue(70 <= summary["D"][0] <= 110, cif_path.name)
                if engine in ("af2", "af2_mono"):
                    self.assertEqual(len(summary), 4, f"{cif_path.name}: {summary}")
                    assert_chain_entity_classes(self, cif_path, engine, protein_chains=("A", "B", "C", "D"))
                    continue
                if engine == "openfold3":
                    self.assertEqual(len(summary), 5, f"{cif_path.name}: {summary}")
                    lig_chains = [cid for cid in summary if cid not in ("A", "B", "C", "D")]
                    self.assertEqual(lig_chains, ["H"], f"{cif_path.name}: {summary}")
                    self.assertEqual(summary["H"][1], ["V8P"], cif_path.name)
                    assert_chain_entity_classes(
                        self, cif_path, engine, protein_chains=("A", "B", "C", "D"), nonpolymer_chains=("H",)
                    )
                    for _, rnames in summary.values():
                        self.assertNotIn("NAG", rnames, cif_path.name)
                        self.assertNotIn("BMA", rnames, cif_path.name)
                    continue
                if engine == "rf3":
                    # RF3 splits multi-CCD glycans into one non-polymer chain per sugar linked by bonds.
                    all_nonpoly = [r for cid, (_, rnames) in summary.items() if cid not in ("A", "B", "C", "D") for r in rnames]
                    self.assertEqual(all_nonpoly.count("NAG"), 6, f"{cif_path.name}: {summary}")
                    self.assertEqual(all_nonpoly.count("BMA"), 1, f"{cif_path.name}: {summary}")
                    self.assertEqual(all_nonpoly.count("V8P"), 1, f"{cif_path.name}: {summary}")
                    for asn_num in (15, 37, 160):
                        dist = closest_atom_distance_any_chain(
                            cif_path, "A", "ASN", "ND2", "NAG", "C1", resnum1=asn_num, exclude_chains2=("A", "B", "C", "D")
                        )
                        self.assertTrue(1.1 <= dist <= 2.0, f"{cif_path.name} RF3 A:ASN{asn_num}-NAG: {dist:.3f} A")
                    n_intra = count_close_atom_pairs(
                        cif_path, "NAG", "O4", ("NAG", "BMA"), "C1", 1.2, 1.7, exclude_chains=("A", "B", "C", "D")
                    )
                    self.assertEqual(n_intra, 4, f"{cif_path.name} RF3 expected 4 intra-glycan O4-C1 bonds, got {n_intra}")
                    continue

                self.assertEqual(set(summary), set("ABCDEFGH"), cif_path.name)
                self.assertEqual(summary["E"][1], ["NAG", "NAG"], cif_path.name)
                self.assertEqual(summary["F"][1], ["NAG", "NAG"], cif_path.name)
                self.assertEqual(summary["G"][1], ["NAG", "NAG", "BMA"], cif_path.name)
                self.assertEqual(summary["H"][1], ["V8P"], cif_path.name)
                assert_chain_entity_classes(
                    self,
                    cif_path,
                    engine,
                    protein_chains=("A", "B", "C", "D"),
                    branched_chains=("E", "F", "G"),
                    nonpolymer_chains=("H",),
                )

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

    def test_predicted_monomer_cifs(self) -> None:
        pred_dir = self._method_dir() / "refold" / "predictions" / "monomer"
        self.assertTrue(pred_dir.exists(), f"Missing monomer predictions directory: {pred_dir}")
        all_cifs = sorted(pred_dir.glob("*.cif"))
        self.assertTrue(all_cifs, f"No monomer CIFs in {pred_dir}")
        for engine in self.engines:
            engine_cifs = filter_engine_cifs(all_cifs, engine)
            self.assertTrue(engine_cifs, f"Missing predicted monomer CIFs for {engine}")
            for cif_path in engine_cifs:
                summary = chain_summary(cif_path)
                self.assertEqual(len(summary), 1, f"Expected single-chain monomer CIF: {cif_path.name}: {summary}")
                self.assertTrue(70 <= summary["A"][0] <= 110, cif_path.name)

    def test_score_tables(self) -> None:
        refold_dir = self._method_dir() / "refold"
        assert_refold_sample_identity(self, refold_dir, self.engines, complex_binder_chains=("D",))

        sel_rows = load_tsv(refold_dir / "refold_selection.tsv")
        selected_ids = {r["design_id"] for r in sel_rows if r.get("refold_selection") == "selected"}
        sample_rows = load_tsv(refold_dir / "refold_sample_scores.tsv")
        for row in sample_rows:
            tool = row["tool"]
            expected_ignored = "" if tool in ("openfold3", "af2", "af2_mono") else "BMAx1"
            self.assertEqual(row["interface_ignored_residues"], expected_ignored, row)
            self.assertTrue(row.get("seed"), f"Empty seed in {row}")
            pred_rel = row.get("predictions_file", "")
            self.assertTrue(pred_rel.startswith("complex/"), f"Expected complex/ prefix in {row}")
            self.assertTrue((refold_dir / "predictions" / pred_rel).exists(), f"Missing {pred_rel}")

            # RF3 atomizes standard polymer residues with inter-chain covalent bonds (ASN-NAG),
            # and Chai-1 retains glycan leaving-group tokens in PAE; upstream ipsae2 0.1.13
            # does not yet map either to PAE tokens.
            score_cols = (
                ("iptm", "plddt", "ipsae", "target_aligned_binder_dockq")
                if tool in ("rf3", "chai1")
                else ("iptm", "plddt", "ipsae", "ipsae2", "target_aligned_binder_dockq")
            )
            for col in score_cols:
                val = parse_finite_float(row.get(col, ""), f"{tool}.{col}")
                self.assertTrue(0.0 <= val <= 1.0, f"{tool}.{col}={val}")
            if tool in ENGINES_WITH_IPTM_BINDER:
                val = parse_finite_float(row.get("iptm_binder", ""), f"{tool}.iptm_binder")
                self.assertTrue(0.0 <= val <= 1.0, f"{tool}.iptm_binder={val}")
            else:
                self.assertEqual(row.get("iptm_binder", ""), "", f"Unexpected iptm_binder for {tool}")

            for col in ("target_aligned_binder_rmsd_all", "monomer_vs_design_rmsd_all", "monomer_vs_complex_rmsd_all"):
                val = parse_finite_float(row.get(col, ""), f"{tool}.{col}")
                self.assertGreaterEqual(val, 0.0, f"{tool}.{col}={val}")

            parse_finite_float(row.get("interface_dG", ""), f"{tool}.interface_dG")
            parse_finite_float(row.get("interface_dSASA", ""), f"{tool}.interface_dSASA")
            for clash_col in ("unrelaxed_clashes", "relaxed_clashes"):
                clashes = parse_finite_float(row.get(clash_col, ""), f"{tool}.{clash_col}")
                self.assertGreaterEqual(clashes, 0.0)
            self.assertTrue(row["interface_residues"], row)
            for tok in row["interface_residues"].split(","):
                self.assertTrue(tok.startswith("D"), f"Unexpected binder chain token {tok} in {row}")

        combined_rows = load_tsv(self._method_dir() / "combined_scores.tsv")
        self.assertTrue(combined_rows)
        refolded_rows = [r for r in combined_rows if r.get(f"{self.engines[0]}_iptm_max")]
        self.assertEqual(len(refolded_rows), len(selected_ids), refolded_rows)
        for row in refolded_rows:
            cid = row.get("id", "")
            self.assertTrue(
                any(cid == did or cid.startswith(f"{did}_") for did in selected_ids),
                f"Unexpected combined_scores row id {cid!r} not in {selected_ids}",
            )
        for row in refolded_rows:
            for engine in self.engines:
                suffixes = (
                    ("iptm_max", "ipsae_max", "target_aligned_binder_rmsd_all", "target_aligned_binder_dockq", "interface_dG")
                    if engine in ("rf3", "chai1")
                    else ("iptm_max", "ipsae_max", "ipsae2_max", "target_aligned_binder_rmsd_all", "target_aligned_binder_dockq", "interface_dG")
                )
                for suffix in suffixes:
                    parse_finite_float(row.get(f"{engine}_{suffix}", ""), f"combined.{engine}_{suffix}")
                if engine in ENGINES_WITH_IPTM_BINDER:
                    parse_finite_float(row.get(f"{engine}_iptm_binder_max", ""), f"combined.{engine}_iptm_binder_max")
            if len(self.engines) > 1:
                self.assertEqual(int(float(row["n_tools"])), len(self.engines), row)
            if "openfold3" in self.engines:
                dropped_col = {c.strip() for c in row.get("openfold3_dropped_entities", "").split(",") if c.strip()}
                self.assertEqual(dropped_col, {"E", "F", "G", "covalent_ligand_bonds"}, row)
            if "boltz" in self.engines:
                self.assertNotIn("boltz_dropped_entities", row)

        report_path = self._method_dir() / "refold" / "entity_report.tsv"
        self.assertTrue(report_path.exists(), f"Missing {report_path}")
        rows = load_tsv(report_path)
        self.assertCountEqual([r["engine"] for r in rows], self.engines)
        report_rows = {r["engine"]: r for r in rows}
        if "openfold3" in self.engines:
            self.assertEqual(report_rows["openfold3"]["status"], "partial", report_rows["openfold3"])
            of3_chains = {c.strip() for c in report_rows["openfold3"]["dropped_chains"].split(",") if c.strip()}
            self.assertEqual(of3_chains, {"E", "F", "G"}, report_rows["openfold3"])
            self.assertEqual(report_rows["openfold3"]["dropped_features"], "covalent_ligand_bonds")
        if "boltz" in self.engines:
            self.assertEqual(report_rows["boltz"]["status"], "full", report_rows["boltz"])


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
