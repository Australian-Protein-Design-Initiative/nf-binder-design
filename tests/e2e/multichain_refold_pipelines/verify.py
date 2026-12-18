#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
# ]
# ///

"""Verify outputs from rfd, rfd_partial, bindcraft, and germinal multi-chain REFOLD e2e runs."""

import argparse
import sys
import unittest
from pathlib import Path
from typing import List, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from e2e_checks import (
    ENGINES_WITH_IPTM_BINDER,
    assert_chain_entity_classes,
    chain_sequence,
    chain_summary,
    filter_engine_cifs,
    load_tsv,
    parse_finite_float,
)


def parse_fasta_entries(path: Path) -> List[Tuple[str, str]]:
    """Parse FASTA records as [(header, sequence)]."""
    entries: List[Tuple[str, str]] = []
    header = None
    seq_parts: List[str] = []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                entries.append((header, "".join(seq_parts)))
            header = line[1:].strip()
            seq_parts = []
        else:
            seq_parts.append(line)
    if header is not None:
        entries.append((header, "".join(seq_parts)))
    return entries


class VerifyMultichainRefoldPipelineE2E(unittest.TestCase):
    outdir: Path
    method: str
    engines: List[str]

    def _refold_dir(self) -> Path:
        return self.outdir / self.method / "refold"

    def test_refold_inputs_and_spec(self) -> None:
        in_dir = self._refold_dir() / "input"
        self.assertFalse((in_dir / "refold_spec.json").exists(), "PDB designs should not emit refold_spec.json")
        dropped_txt = (in_dir / "dropped_chains.txt").read_text().strip()
        self.assertEqual(dropped_txt, "", f"Unexpected dropped_chains.txt for protein-only designs: {dropped_txt}")

        target_chains_rows = load_tsv(in_dir / "target_chains.tsv")
        expected_target_chains = ["A"] if self.method == "bindcraft" else (["B"] if self.method in ("rfd", "rfd_partial") else ["A", "B"])
        self.assertEqual([r["design_chain"] for r in target_chains_rows], expected_target_chains, target_chains_rows)

        target_entries = parse_fasta_entries(in_dir / "targets.fasta")
        binder_entries = parse_fasta_entries(in_dir / "binders.fasta")
        self.assertTrue(binder_entries, "No binder entries in refold/input/binders.fasta")

        target_seqs = [seq for _, seq in target_entries]
        if self.method == "bindcraft":
            # ColabDesign merges 6XNG_CD_dimer chains A,B (113 + 111 = 224 aa) into chain A.
            self.assertEqual(len(target_seqs), 1, f"Expected 1 merged target chain for bindcraft: {target_entries}")
            self.assertEqual(len(target_seqs[0]), 224, f"Expected 224 aa merged target: {len(target_seqs[0])}")
            self.assertTrue(target_seqs[0].startswith("TQVEQSPQ"))
        elif self.method in ("rfd", "rfd_partial"):
            # RFdiffusion merges receptor chains A,B (71 + 74 = 145 aa) into chain B.
            self.assertEqual(len(target_seqs), 1, f"Expected 1 merged target chain for {self.method}: {target_entries}")
            self.assertEqual(len(target_seqs[0]), 145, f"Expected 145 aa merged target: {len(target_seqs[0])}")
            self.assertTrue(target_seqs[0].startswith("RPCLVCS"))
        else:
            self.assertEqual(len(target_seqs), 2, f"Expected 2 target chains for {self.method}: {target_entries}")
            self.assertEqual(len(target_seqs[0]), 71, f"Expected 71 aa chain 1: {len(target_seqs[0])}")
            self.assertEqual(len(target_seqs[1]), 74, f"Expected 74 aa chain 2: {len(target_seqs[1])}")
            self.assertTrue(target_seqs[0].startswith("RPCLVCS"))
            self.assertTrue(target_seqs[1].startswith("ARPCLVCS"))

    def test_predicted_complex_cifs(self) -> None:
        pred_dir = self._refold_dir() / "predictions" / "complex"
        all_cifs = sorted(pred_dir.glob("*.cif"))
        self.assertTrue(all_cifs, f"No predicted complex CIFs in {pred_dir}")

        expected_chains = 3 if self.method == "germinal" else 2
        for engine in self.engines:
            engine_cifs = filter_engine_cifs(all_cifs, engine)
            self.assertTrue(engine_cifs, f"Missing predicted complex CIFs for {engine}")
            for cif_path in engine_cifs:
                summary = chain_summary(cif_path)
                expected_ids = ("A", "B", "C") if self.method == "germinal" else ("A", "B")
                self.assertEqual(set(summary), set(expected_ids), f"{cif_path.name}: {summary}")
                assert_chain_entity_classes(self, cif_path, engine, protein_chains=expected_ids)
                if self.method == "bindcraft":
                    seq_a = chain_sequence(cif_path, "A")
                    seq_b = chain_sequence(cif_path, "B")
                    self.assertTrue(seq_a.startswith("TQVEQSPQ") and len(seq_a) == 224, cif_path.name)
                    self.assertTrue(60 <= len(seq_b) <= 85, f"Expected 60-85 aa binder on B in {cif_path.name}: {len(seq_b)}")
                elif self.method in ("rfd", "rfd_partial"):
                    seq_a = chain_sequence(cif_path, "A")
                    seq_b = chain_sequence(cif_path, "B")
                    self.assertTrue(seq_a.startswith("RPCLVCS") and len(seq_a) == 145, cif_path.name)
                    if self.method == "rfd_partial":
                        self.assertEqual(len(seq_b), 45, f"Expected 45-aa binder on B in {cif_path.name}: {len(seq_b)}")
                else:
                    seq_a = chain_sequence(cif_path, "A")
                    seq_b = chain_sequence(cif_path, "B")
                    self.assertTrue(seq_a.startswith("RPCLVCS") and len(seq_a) == 71, cif_path.name)
                    self.assertTrue(seq_b.startswith("ARPCLVCS") and len(seq_b) == 74, cif_path.name)

    def test_predicted_monomer_cifs(self) -> None:
        pred_dir = self._refold_dir() / "predictions" / "monomer"
        self.assertTrue(pred_dir.exists(), f"Missing monomer predictions directory: {pred_dir}")
        all_cifs = sorted(pred_dir.glob("*.cif"))
        self.assertTrue(all_cifs, f"No monomer CIFs in {pred_dir}")
        for engine in self.engines:
            engine_cifs = filter_engine_cifs(all_cifs, engine)
            self.assertTrue(engine_cifs, f"Missing predicted monomer CIFs for {engine}")
            for cif_path in engine_cifs:
                summary = chain_summary(cif_path)
                self.assertEqual(len(summary), 1, f"Expected 1-chain monomer CIF: {cif_path.name}: {summary}")
                if self.method == "rfd_partial":
                    self.assertEqual(summary["A"][0], 45, f"Expected 45-aa monomer binder in {cif_path.name}: {summary}")

    def test_score_tables(self) -> None:
        refold_dir = self._refold_dir()
        sel_rows = load_tsv(refold_dir / "refold_selection.tsv")
        self.assertTrue(any(r.get("refold_selection") == "selected" for r in sel_rows), sel_rows)

        sample_rows = load_tsv(refold_dir / "refold_sample_scores.tsv")
        self.assertTrue(sample_rows, "Empty refold_sample_scores.tsv")
        tools_seen = {r["tool"] for r in sample_rows}
        self.assertEqual(tools_seen, set(self.engines))

        for row in sample_rows:
            tool = row["tool"]
            self.assertTrue(row.get("seed"), f"Empty seed in {row}")
            pred_rel = row.get("predictions_file", "")
            self.assertTrue(pred_rel.startswith("complex/"), f"Expected complex/ prefix in {row}")
            self.assertTrue((refold_dir / "predictions" / pred_rel).exists(), f"Missing {pred_rel}")

            for col in ("iptm", "plddt", "ipsae", "ipsae2"):
                val = parse_finite_float(row.get(col, ""), f"{tool}.{col}")
                self.assertTrue(0.0 <= val <= 1.0, f"{tool}.{col}={val}")

            # DockQ emits NaN on short smoke decoys with no overlapping native interface contacts.
            dockq_raw = (row.get("target_aligned_binder_dockq") or "").strip()
            self.assertTrue(dockq_raw, f"Empty {tool}.target_aligned_binder_dockq")
            if dockq_raw.lower() != "nan":
                dockq_val = parse_finite_float(dockq_raw, f"{tool}.target_aligned_binder_dockq")
                self.assertTrue(0.0 <= dockq_val <= 1.0, f"{tool}.target_aligned_binder_dockq={dockq_val}")

            if tool in ENGINES_WITH_IPTM_BINDER:
                val = parse_finite_float(row.get("iptm_binder", ""), f"{tool}.iptm_binder")
                self.assertTrue(0.0 <= val <= 1.0, f"{tool}.iptm_binder={val}")
            else:
                self.assertEqual(row.get("iptm_binder", ""), "", f"Unexpected iptm_binder for {tool}")

            for col in (
                "target_aligned_binder_rmsd_all",
                "monomer_vs_design_rmsd_all",
                "monomer_vs_complex_rmsd_all",
            ):
                val = parse_finite_float(row.get(col, ""), f"{tool}.{col}")
                self.assertGreaterEqual(val, 0.0, f"{tool}.{col}={val}")

            parse_finite_float(row.get("interface_dG", ""), f"{tool}.interface_dG")


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify multi-chain REFOLD pipeline e2e outputs.")
    parser.add_argument("outdir", type=Path, help="Published results directory.")
    parser.add_argument(
        "--method",
        required=True,
        choices=["rfd", "rfd_partial", "bindcraft", "germinal"],
        help="Design workflow method directory to inspect.",
    )
    parser.add_argument(
        "--engines",
        default="esmfold2_fast,boltz,openfold3",
        help="Comma-separated refold engines expected in predictions and scores.",
    )
    args = parser.parse_args()

    VerifyMultichainRefoldPipelineE2E.outdir = args.outdir
    VerifyMultichainRefoldPipelineE2E.method = args.method
    VerifyMultichainRefoldPipelineE2E.engines = [e.strip() for e in args.engines.split(",") if e.strip()]

    suite = unittest.defaultTestLoader.loadTestsFromTestCase(VerifyMultichainRefoldPipelineE2E)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    sys.exit(0 if result.wasSuccessful() else 1)


if __name__ == "__main__":
    main()
