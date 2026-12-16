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
from e2e_checks import chain_sequence, chain_summary, check_spec_dir, load_tsv

DNA_RESNAMES = {"DA", "DC", "DG", "DT"}


class Verify1LatE2E(unittest.TestCase):
    outdir: Path
    method: str
    engines: List[str]

    def _method_dir(self) -> Path:
        return self.outdir / self.method

    def test_refold_spec_and_bonds(self) -> None:
        spec, _, drops, bond_check, dropped_txt = check_spec_dir(self._method_dir() / "refold" / "input")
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

    def test_predicted_complex_cifs(self) -> None:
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
                prot_seqs = [
                    chain_sequence(cif_path, cid)
                    for cid, (_, rnames) in summary.items()
                    if rnames and rnames[0] not in DNA_RESNAMES and rnames != ["ZN"]
                ]
                dna_lens = [
                    count
                    for count, rnames in summary.values()
                    if set(rnames).issubset(DNA_RESNAMES)
                ]
                zn_count = sum(1 for _, rnames in summary.values() if rnames == ["ZN"])

                self.assertTrue(any(s.startswith("RPCLVCS") and len(s) == 71 for s in prot_seqs), cif_path.name)
                self.assertTrue(any(s.startswith("ARPCLVCS") and len(s) == 74 for s in prot_seqs), cif_path.name)
                binder_seqs = [s for s in prot_seqs if 40 <= len(s) <= 50]
                self.assertEqual(len(binder_seqs), 2, f"{cif_path.name}: {prot_seqs}")
                self.assertEqual(dna_lens, [19, 19], f"{cif_path.name}: {summary}")
                if self.method == "rfd4_proteina":
                    self.assertEqual(zn_count, 4, f"{cif_path.name}: expected 4 ZN")

    def test_score_tables(self) -> None:
        sample_rows = load_tsv(self._method_dir() / "refold" / "refold_sample_scores.tsv")
        self.assertTrue(sample_rows)
        tools_seen = {r["tool"] for r in sample_rows}
        self.assertEqual(tools_seen, set(self.engines))
        for row in sample_rows:
            self.assertTrue(row["iptm"], f"Empty iptm in {row}")
            self.assertTrue(row["interface_residues"], f"Empty interface_residues in {row}")
            for tok in row["interface_residues"].split(","):
                self.assertIn(tok[0], {"C", "D"}, f"Unexpected binder chain token {tok} in {row}")

        combined_rows = load_tsv(self._method_dir() / "combined_scores.tsv")
        self.assertTrue(combined_rows)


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
    args = parser.parse_args()

    Verify1LatE2E.outdir = args.outdir
    Verify1LatE2E.method = args.method
    Verify1LatE2E.engines = [e.strip() for e in args.engines.split(",") if e.strip()]

    suite = unittest.defaultTestLoader.loadTestsFromTestCase(Verify1LatE2E)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    sys.exit(0 if result.wasSuccessful() else 1)


if __name__ == "__main__":
    main()
