#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
# ]
# ///

"""Verify outputs from --method fold and --method fold_pulldown on the 6XNG mmCIF assembly."""

import argparse
import json
import sys
import unittest
from pathlib import Path
from typing import List

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from e2e_checks import (
    ENGINES_WITH_IPTM_BINDER,
    assert_chain_entity_classes,
    chain_sequence,
    chain_summary,
    closest_atom_distance,
    closest_atom_distance_any_chain,
    count_close_atom_pairs,
    filter_engine_cifs,
    load_tsv,
    parse_fasta_entries,
    parse_finite_float,
)


class VerifyFoldAssemblyE2E(unittest.TestCase):
    outdir: Path
    mode: str
    engines: List[str]

    def _root_dir(self) -> Path:
        return self.outdir / self.mode

    def test_spec_and_bond_check(self) -> None:
        in_dir = self._root_dir() / "input"
        spec = json.loads((in_dir / f"{self.mode}_spec.json").read_text())
        bond_check = json.loads((in_dir / f"{self.mode}_spec_bond_check.json").read_text())
        drops = json.loads((in_dir / f"{self.mode}_spec_drops.json").read_text())
        self.assertEqual(bond_check.get("errors"), [])
        self.assertEqual(drops.get("dropped"), [])
        self.assertEqual(len(spec.get("bondedAtomPairs", [])), 7)

    def test_predicted_cifs_and_bonds(self) -> None:
        pred_dir = self._root_dir() / "predictions"
        all_cifs = sorted(pred_dir.glob("*.cif"))
        self.assertTrue(all_cifs, f"No predicted CIFs in {pred_dir}")

        has_binder = self.mode == "fold_pulldown"
        n_prot = 4 if has_binder else 3
        prot_chains = ("A", "B", "C", "D") if has_binder else ("A", "B", "C")
        gly_chains = ("E", "F", "G") if has_binder else ("D", "E", "F")
        v8p_chain = "H" if has_binder else "G"

        expected_binders = {seq for _, seq in parse_fasta_entries(Path(__file__).resolve().parent / "binders.fasta")} if has_binder else set()
        for engine in self.engines:
            engine_cifs = filter_engine_cifs(all_cifs, engine)
            self.assertTrue(engine_cifs, f"Missing predicted CIFs for {engine}")
            seen_binders = set()
            if has_binder:
                self.assertGreaterEqual(len(engine_cifs), len(expected_binders), f"Expected >={len(expected_binders)} pulldown binder CIFs for {engine}")
            for cif_path in engine_cifs:
                summary = chain_summary(cif_path)
                self.assertEqual(summary["A"][0], 175, cif_path.name)
                self.assertEqual(summary["B"][0], 113, cif_path.name)
                self.assertEqual(summary["C"][0], 111, cif_path.name)
                if has_binder:
                    self.assertEqual(summary["D"][0], 60, cif_path.name)
                    seen_binders.add(chain_sequence(cif_path, "D"))

                if engine in ("af2", "af2_mono"):
                    self.assertEqual(len(summary), n_prot, f"{cif_path.name}: {summary}")
                    assert_chain_entity_classes(self, cif_path, engine, protein_chains=prot_chains)
                    continue
                if engine == "openfold3":
                    self.assertEqual(len(summary), n_prot + 1, f"{cif_path.name}: {summary}")
                    lig_chains = [c for c in summary if c not in prot_chains]
                    self.assertEqual(lig_chains, [v8p_chain], f"{cif_path.name}: {summary}")
                    self.assertEqual(summary[v8p_chain][1], ["V8P"], cif_path.name)
                    assert_chain_entity_classes(
                        self, cif_path, engine, protein_chains=prot_chains, nonpolymer_chains=(v8p_chain,)
                    )
                    continue
                if engine == "rf3":
                    all_nonpoly = [r for cid, (_, rnames) in summary.items() if cid not in prot_chains for r in rnames]
                    self.assertEqual(all_nonpoly.count("NAG"), 6, f"{cif_path.name}: {summary}")
                    self.assertEqual(all_nonpoly.count("BMA"), 1, f"{cif_path.name}: {summary}")
                    self.assertEqual(all_nonpoly.count("V8P"), 1, f"{cif_path.name}: {summary}")
                    for asn_num in (15, 37, 160):
                        dist = closest_atom_distance_any_chain(
                            cif_path, "A", "ASN", "ND2", "NAG", "C1", resnum1=asn_num, exclude_chains2=prot_chains
                        )
                        self.assertTrue(1.1 <= dist <= 2.0, f"{cif_path.name} RF3 A:ASN{asn_num}-NAG: {dist:.3f} A")
                    n_intra = count_close_atom_pairs(
                        cif_path, "NAG", "O4", ("NAG", "BMA"), "C1", 1.2, 1.7, exclude_chains=prot_chains
                    )
                    self.assertEqual(n_intra, 4, f"{cif_path.name} RF3 intra-glycan count={n_intra}")
                    continue

                self.assertEqual(set(summary), set(prot_chains) | set(gly_chains) | {v8p_chain}, cif_path.name)
                self.assertEqual(summary[gly_chains[0]][1], ["NAG", "NAG"], cif_path.name)
                self.assertEqual(summary[gly_chains[1]][1], ["NAG", "NAG"], cif_path.name)
                self.assertEqual(summary[gly_chains[2]][1], ["NAG", "NAG", "BMA"], cif_path.name)
                self.assertEqual(summary[v8p_chain][1], ["V8P"], cif_path.name)
                assert_chain_entity_classes(
                    self,
                    cif_path,
                    engine,
                    protein_chains=prot_chains,
                    branched_chains=gly_chains,
                    nonpolymer_chains=(v8p_chain,),
                )
                for gly_chain, asn_num in zip(gly_chains, (15, 37, 160)):
                    dist = closest_atom_distance(
                        cif_path, "A", "ASN", "ND2", gly_chain, "NAG", "C1", resnum1=asn_num
                    )
                    self.assertTrue(1.1 <= dist <= 1.8, f"{cif_path.name} A:ASN{asn_num}-{gly_chain}: {dist:.3f} A")
            if has_binder:
                self.assertEqual(
                    seen_binders,
                    expected_binders,
                    f"{engine}: expected distinct pulldown binder sequences {expected_binders}, got {seen_binders}",
                )

    def test_score_tables(self) -> None:
        scores_name = "fold_pulldown_scores.tsv" if self.mode == "fold_pulldown" else "fold_scores.tsv"
        rows = load_tsv(self._root_dir() / scores_name)
        self.assertTrue(rows, f"Empty {scores_name}")
        self.assertEqual({r["tool"] for r in rows}, set(self.engines))
        for row in rows:
            tool = row["tool"]
            self.assertTrue(row.get("seed"), f"Empty seed in {row}")
            # RF3 atomizes standard polymer residues with inter-chain covalent bonds (ASN-NAG),
            # and Chai-1 retains glycan leaving-group tokens in PAE; upstream ipsae2 0.1.13
            # does not yet map either to PAE tokens.
            score_cols = ("iptm", "plddt", "ipsae") if tool in ("rf3", "chai1") else ("iptm", "plddt", "ipsae", "ipsae2")
            for col in score_cols:
                val = parse_finite_float(row.get(col, ""), f"{tool}.{col}")
                self.assertTrue(0.0 <= val <= 1.0, f"{tool}.{col}={val}")
            if self.mode == "fold_pulldown":
                if tool in ENGINES_WITH_IPTM_BINDER:
                    val = parse_finite_float(row.get("iptm_binder", ""), f"{tool}.iptm_binder")
                    self.assertTrue(0.0 <= val <= 1.0, f"{tool}.iptm_binder={val}")
                else:
                    self.assertEqual(row.get("iptm_binder", ""), "")

        if self.mode == "fold_pulldown":
            summary_rows = load_tsv(self._root_dir() / "fold_pulldown_summary.tsv")
            self.assertTrue(summary_rows)
            self.assertEqual({r["tool"] for r in summary_rows}, set(self.engines))
            for row in summary_rows:
                if row["tool"] not in ("rf3", "chai1"):
                    parse_finite_float(row.get("ipsae2_max", ""), "summary.ipsae2_max")
                if len(self.engines) > 1:
                    self.assertEqual(int(float(row["n_tools"])), len(self.engines), row)


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify fold / fold_pulldown mmCIF assembly e2e outputs.")
    parser.add_argument("outdir", type=Path, help="Published results directory.")
    parser.add_argument("--mode", default="fold", choices=["fold", "fold_pulldown"])
    parser.add_argument("--engines", default="esmfold2_fast,boltz,chai1,rf3,openfold3")
    args = parser.parse_args()

    VerifyFoldAssemblyE2E.outdir = args.outdir
    VerifyFoldAssemblyE2E.mode = args.mode
    VerifyFoldAssemblyE2E.engines = [e.strip() for e in args.engines.split(",") if e.strip()]

    suite = unittest.defaultTestLoader.loadTestsFromTestCase(VerifyFoldAssemblyE2E)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    sys.exit(0 if result.wasSuccessful() else 1)


if __name__ == "__main__":
    main()
