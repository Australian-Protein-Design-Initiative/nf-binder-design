#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
# ]
# ///

"""Verify outputs from the 1LAT (protein homodimer + dsDNA + ZN + 2-chain binder) e2e run."""

import argparse
import sys
import unittest
from pathlib import Path
from typing import Dict, List

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from e2e_checks import (
    ENGINES_WITH_IPTM_BINDER,
    assert_chain_entity_classes,
    assert_refold_sample_identity,
    chain_sequence,
    chain_summary,
    check_spec_dir,
    filter_engine_cifs,
    load_tsv,
    parse_finite_float,
)

DNA_RESNAMES = {"DA", "DC", "DG", "DT"}


class Verify1LatE2E(unittest.TestCase):
    outdir: Path
    method: str
    engines: List[str]
    min_designs: int = 2
    min_samples: int = 1

    def _method_dir(self) -> Path:
        return self.outdir / self.method

    def test_refold_spec_and_bonds(self) -> None:
        spec, _, drops, bond_check, dropped_txt = check_spec_dir(self._method_dir() / "refold" / "input")
        if "af2" in self.engines or "af2_mono" in self.engines:
            self.assertTrue(dropped_txt, "Expected dropped_chains.txt for protein-only AF2")
        else:
            self.assertEqual(dropped_txt, "")
        self.assertEqual(drops.get("dropped"), [])
        self.assertEqual(bond_check.get("errors"), [])

        proteins: Dict[str, str] = {}
        dna_entries = []
        zn_chains: List[str] = []
        for entry in spec["sequences"]:
            if "protein" in entry:
                info = entry["protein"]
                ids = info["id"] if isinstance(info["id"], list) else [info["id"]]
                for cid in ids:
                    proteins[cid] = info["sequence"]
            elif "dna" in entry:
                dna_entries.append(entry["dna"])
            elif "ligand" in entry:
                info = entry["ligand"]
                if info.get("ccdCodes") == ["ZN"]:
                    ids = info["id"] if isinstance(info["id"], list) else [info["id"]]
                    zn_chains.extend(ids)

        self.assertTrue(proteins.get("A", "").startswith("RPCLVCS"))
        self.assertEqual(len(proteins["A"]), 71)
        self.assertTrue(proteins.get("B", "").startswith("ARPCLVCS"))
        self.assertEqual(len(proteins["B"]), 74)
        self.assertEqual(len(dna_entries), 1)
        self.assertEqual(dna_entries[0]["id"], ["C", "D"])
        self.assertEqual(dna_entries[0]["sequence"], "TTCCAGAACATGTTCTGGA")

        expected_binders = ("I", "J") if self.method == "rfd4_proteina" else ("E", "F")
        for bchain in expected_binders:
            self.assertIn(bchain, proteins)
            self.assertTrue(40 <= len(proteins[bchain]) <= 50, f"{bchain} length {len(proteins[bchain])}")

        if self.method == "rfd4_proteina":
            self.assertEqual(sorted(zn_chains), ["E", "F", "G", "H"])
        else:
            self.assertEqual(len(zn_chains), 4, f"Expected 4 ZN chains in {self.method} spec, got {zn_chains}")

    def test_predicted_complex_cifs(self) -> None:
        pred_dir = self._method_dir() / "refold" / "predictions" / "complex"
        all_cifs = sorted(pred_dir.glob("*.cif"))
        self.assertTrue(all_cifs, f"No predicted complex CIFs in {pred_dir}")

        for engine in self.engines:
            engine_cifs = filter_engine_cifs(all_cifs, engine)
            self.assertTrue(engine_cifs, f"Missing predicted complex CIFs for {engine}")
            for cif_path in engine_cifs:
                summary = chain_summary(cif_path)
                seq_a = chain_sequence(cif_path, "A")
                seq_b = chain_sequence(cif_path, "B")
                seq_c = chain_sequence(cif_path, "C")
                seq_d = chain_sequence(cif_path, "D")
                self.assertTrue(seq_a.startswith("RPCLVCS") and len(seq_a) == 71, cif_path.name)
                self.assertTrue(seq_b.startswith("ARPCLVCS") and len(seq_b) == 74, cif_path.name)
                self.assertTrue(40 <= len(seq_c) <= 50, f"{cif_path.name} C len {len(seq_c)}")
                self.assertTrue(40 <= len(seq_d) <= 50, f"{cif_path.name} D len {len(seq_d)}")

                if engine in ("af2", "af2_mono"):
                    self.assertEqual(set(summary), set("ABCD"), f"{cif_path.name}: {summary}")
                    assert_chain_entity_classes(self, cif_path, engine, protein_chains=("A", "B", "C", "D"))
                    continue
                self.assertEqual(set(summary), set("ABCDEFGHIJ"), f"{cif_path.name}: {summary}")
                for dna_cid in ("E", "F"):
                    self.assertEqual(summary[dna_cid][0], 19, cif_path.name)
                    self.assertTrue(set(summary[dna_cid][1]).issubset(DNA_RESNAMES), f"{cif_path.name} {dna_cid}")
                for zn_cid in ("G", "H", "I", "J"):
                    self.assertEqual(summary[zn_cid][1], ["ZN"], f"{cif_path.name} {zn_cid}")
                assert_chain_entity_classes(
                    self,
                    cif_path,
                    engine,
                    protein_chains=("A", "B", "C", "D"),
                    dna_chains=("E", "F"),
                    nonpolymer_chains=("G", "H", "I", "J"),
                )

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
                self.assertEqual(len(summary), 2, f"Expected 2-chain binder CIF: {cif_path.name}: {summary}")

    def test_score_tables(self) -> None:
        refold_dir = self._method_dir() / "refold"
        assert_refold_sample_identity(
            self,
            refold_dir,
            self.engines,
            complex_binder_chains=("C", "D"),
            min_designs=self.min_designs,
            min_samples_per_design=self.min_samples,
        )

        sel_rows = load_tsv(refold_dir / "refold_selection.tsv")
        selected_ids = {r["design_id"] for r in sel_rows if r.get("refold_selection") == "selected"}
        sample_rows = load_tsv(refold_dir / "refold_sample_scores.tsv")
        for row in sample_rows:
            tool = row["tool"]
            self.assertTrue(row.get("seed"), f"Empty seed in {row}")
            pred_rel = row.get("predictions_file", "")
            self.assertTrue(pred_rel.startswith("complex/"), f"Expected complex/ prefix in {row}")
            self.assertTrue((refold_dir / "predictions" / pred_rel).exists(), f"Missing {pred_rel}")

            for col in ("iptm", "plddt", "ipsae", "ipsae2", "target_aligned_binder_dockq"):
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
            n_iface = int(float(row.get("interface_nres", "0") or 0))
            if n_iface > 0:
                self.assertTrue(row["interface_residues"], f"Empty interface_residues in {row}")
                for tok in row["interface_residues"].split(","):
                    self.assertIn(tok[0], {"C", "D"}, f"Unexpected binder chain token {tok} in {row}")
            else:
                self.assertEqual(row.get("interface_residues", ""), "", f"Unexpected interface_residues with nres=0 in {row}")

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
                for suffix in (
                    "iptm_max", "ipsae_max", "ipsae2_max",
                    "target_aligned_binder_rmsd_all", "target_aligned_binder_dockq", "interface_dG",
                ):
                    parse_finite_float(row.get(f"{engine}_{suffix}", ""), f"combined.{engine}_{suffix}")
                if engine in ENGINES_WITH_IPTM_BINDER:
                    parse_finite_float(row.get(f"{engine}_iptm_binder_max", ""), f"combined.{engine}_iptm_binder_max")
            if len(self.engines) > 1:
                self.assertEqual(int(float(row["n_tools"])), len(self.engines), row)


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify 1LAT multi-chain DNA e2e outputs.")
    parser.add_argument("outdir", type=Path, help="Published results directory.")
    parser.add_argument(
        "--method",
        default="rfd4_proteina",
        choices=["rfd4_proteina", "rfd3"],
        help="Design workflow method directory to inspect.",
    )
    parser.add_argument(
        "--engines",
        default="esmfold2,esmfold2_fast,af3,protenix,openfold3",
        help="Comma-separated refold engines expected in predictions and scores.",
    )
    parser.add_argument("--min-designs", type=int, default=2, help="Minimum selected designs expected.")
    parser.add_argument("--min-samples", type=int, default=1, help="Minimum samples per design per engine.")
    args = parser.parse_args()

    Verify1LatE2E.outdir = args.outdir
    Verify1LatE2E.method = args.method
    Verify1LatE2E.engines = [e.strip() for e in args.engines.split(",") if e.strip()]
    Verify1LatE2E.min_designs = args.min_designs
    Verify1LatE2E.min_samples = args.min_samples

    suite = unittest.defaultTestLoader.loadTestsFromTestCase(Verify1LatE2E)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    sys.exit(0 if result.wasSuccessful() else 1)


if __name__ == "__main__":
    main()
