#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
# ]
# ///

"""Shared gemmi and TSV helpers for end-to-end output verification."""

import csv
import json
import math
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import gemmi

ENGINES_WITH_IPTM_BINDER = frozenset({
    "esmfold2",
    "esmfold2_fast",
    "af3",
    "protenix",
    "openfold3",
    "chai1",
    "boltz",
})


def load_tsv(path: Path) -> List[Dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def filter_engine_cifs(all_cifs: Sequence[Path], engine: str) -> List[Path]:
    return [
        p for p in all_cifs
        if p.name.startswith(f"{engine}_")
        and (engine != "esmfold2" or not p.name.startswith("esmfold2_fast_"))
    ]


def parse_finite_float(raw: str, label: str) -> float:
    if raw is None or str(raw).strip() == "":
        raise AssertionError(f"Empty numeric value for {label}")
    val = float(raw)
    if not math.isfinite(val):
        raise AssertionError(f"Non-finite numeric value {raw!r} for {label}")
    return val


def closest_atom_distance_any_chain(
    cif_path: Path,
    chain1: str,
    resname1: str,
    atom1: str,
    resname2: str,
    atom2: str,
    resnum1: Optional[int] = None,
    exclude_chains2: Sequence[str] = (),
) -> float:
    """Shortest distance (A) from chain1:resname1:atom1 to resname2:atom2 on any other chain."""
    st = _read_structure(cif_path)
    model = st[0]
    c1 = model[chain1]
    atoms1 = [
        r[atom1][0].pos
        for r in c1
        if r.name == resname1 and atom1 in r and (resnum1 is None or r.seqid.num == resnum1)
    ]
    excluded = set(exclude_chains2)
    atoms2 = [
        r[atom2][0].pos
        for ch in model
        if ch.name not in excluded
        for r in ch
        if r.name == resname2 and atom2 in r
    ]
    if not atoms1 or not atoms2:
        raise AssertionError(
            f"Missing atoms in {cif_path.name}: "
            f"{chain1}:{resname1}({resnum1}):{atom1} ({len(atoms1)}) / "
            f"*:{resname2}:{atom2} ({len(atoms2)})"
        )
    return min(p1.dist(p2) for p1 in atoms1 for p2 in atoms2)


def count_close_atom_pairs(
    cif_path: Path,
    resname1: str,
    atom1: str,
    resnames2: Sequence[str],
    atom2: str,
    min_dist: float,
    max_dist: float,
    exclude_chains: Sequence[str] = (),
) -> int:
    """Count distinct residue pairs across non-excluded chains with atom1-atom2 in [min_dist, max_dist]."""
    st = _read_structure(cif_path)
    model = st[0]
    excluded = set(exclude_chains)
    r2_set = set(resnames2)
    group1 = [
        (ch.name, r.seqid.num, r[atom1][0].pos)
        for ch in model
        if ch.name not in excluded
        for r in ch
        if r.name == resname1 and atom1 in r
    ]
    group2 = [
        (ch.name, r.seqid.num, r[atom2][0].pos)
        for ch in model
        if ch.name not in excluded
        for r in ch
        if r.name in r2_set and atom2 in r
    ]
    pairs = set()
    for c1, n1, p1 in group1:
        for c2, n2, p2 in group2:
            if (c1, n1) == (c2, n2):
                continue
            d = p1.dist(p2)
            if min_dist <= d <= max_dist:
                pairs.add(((c1, n1), (c2, n2)))
    return len(pairs)


def _read_structure(cif_path: Path) -> gemmi.Structure:
    """Read an mmCIF structure, filling default occupancy when an engine omits it."""
    st = gemmi.read_structure(str(cif_path))
    if len(st) > 0:
        return st
    doc = gemmi.cif.read_file(str(cif_path))
    block = doc.sole_block()
    atom_site = block.get_mmcif_category("_atom_site.")
    if atom_site and "occupancy" not in atom_site and atom_site.get("id"):
        # OpenFold3's biotite writer omits _atom_site.occupancy, which causes gemmi to skip models.
        atom_site["occupancy"] = ["1.0"] * len(atom_site["id"])
        block.set_mmcif_category("_atom_site.", atom_site)
        st = gemmi.make_structure_from_block(block)
    return st


def chain_summary(cif_path: Path) -> Dict[str, Tuple[int, List[str]]]:
    """Return {chain_id: (residue_count, [residue_names])} for model 0 of a structure."""
    st = _read_structure(cif_path)
    model = st[0]
    return {
        chain.name: (len(chain), [res.name for res in chain])
        for chain in model
    }


def chain_entity_types(cif_path: Path) -> Dict[str, Tuple[str, str]]:
    """Return {chain_id: (entity_type, polymer_type)} for model 0 of cif_path.

    Returns `{}` when the structure omits `_entity` tables (e.g. RF3).
    """
    st = _read_structure(cif_path)
    if not st.entities:
        return {}
    by_subchain: Dict[str, Tuple[str, str]] = {}
    for ent in st.entities:
        etype = ent.entity_type.name
        ptype = ent.polymer_type.name if ent.entity_type == gemmi.EntityType.Polymer else "-"
        for sub in ent.subchains:
            by_subchain[sub] = (etype, ptype)
    out: Dict[str, Tuple[str, str]] = {}
    for ch in st[0]:
        sub_ids = [r.subchain for r in ch if r.subchain]
        sub = sub_ids[0] if sub_ids else ch.name
        if sub in by_subchain:
            out[ch.name] = by_subchain[sub]
    return out


def residue_name_at(cif_path: Path, chain_id: str, resnum: int) -> Optional[str]:
    """Return residue name at `(chain_id, resnum)` in model 0, or None if missing."""
    st = _read_structure(cif_path)
    model = st[0]
    if chain_id not in [ch.name for ch in model]:
        return None
    for res in model[chain_id]:
        if res.seqid.num == resnum:
            return res.name
    return None


def assert_chain_entity_classes(
    testcase,
    cif_path: Path,
    engine: str,
    protein_chains: Sequence[str],
    dna_chains: Sequence[str] = (),
    branched_chains: Sequence[str] = (),
    nonpolymer_chains: Sequence[str] = (),
) -> None:
    """Assert expected mmCIF entity_type / polymer_type class labels per engine."""
    if engine == "rf3":
        return
    etypes = chain_entity_types(cif_path)
    testcase.assertTrue(etypes, f"{cif_path.name} ({engine}): missing _entity records")
    expected_set = set(protein_chains) | set(dna_chains) | set(branched_chains) | set(nonpolymer_chains)
    testcase.assertEqual(set(etypes), expected_set, f"{cif_path.name} ({engine}): {etypes}")

    if engine == "openfold3":
        for c in protein_chains:
            testcase.assertEqual(etypes[c][0], "Polymer", f"{cif_path.name} {c}: {etypes[c]}")
        for c in dna_chains:
            testcase.assertEqual(etypes[c][0], "Polymer", f"{cif_path.name} {c}: {etypes[c]}")
        for c in nonpolymer_chains:
            testcase.assertEqual(etypes[c], ("NonPolymer", "-"), f"{cif_path.name} {c}: {etypes[c]}")
        return

    for c in protein_chains:
        testcase.assertEqual(etypes[c], ("Polymer", "PeptideL"), f"{cif_path.name} {c}: {etypes[c]}")
    for c in dna_chains:
        testcase.assertEqual(etypes[c], ("Polymer", "Dna"), f"{cif_path.name} {c}: {etypes[c]}")
    for c in nonpolymer_chains:
        testcase.assertEqual(etypes[c], ("NonPolymer", "-"), f"{cif_path.name} {c}: {etypes[c]}")

    if engine in ("esmfold2", "esmfold2_fast"):
        for c in branched_chains:
            testcase.assertEqual(etypes[c], ("NonPolymer", "-"), f"{cif_path.name} {c}: {etypes[c]}")
    elif engine == "protenix":
        for c in branched_chains:
            testcase.assertIn(
                etypes[c], (("Branched", "-"), ("NonPolymer", "-")), f"{cif_path.name} {c}: {etypes[c]}"
            )
    else:
        for c in branched_chains:
            testcase.assertEqual(etypes[c], ("Branched", "-"), f"{cif_path.name} {c}: {etypes[c]}")


def chain_sequence(cif_path: Path, chain_id: str) -> str:
    """Return the one-letter polymer sequence observed in model 0 for chain_id."""
    st = _read_structure(cif_path)
    chain = st[0][chain_id]
    return gemmi.one_letter_code([res.name for res in chain])


def closest_atom_distance(
    cif_path: Path,
    chain1: str,
    resname1: str,
    atom1: str,
    chain2: str,
    resname2: str,
    atom2: str,
    resnum1: Optional[int] = None,
    resnum2: Optional[int] = None,
) -> float:
    """Measure shortest Euclidean distance (A) between matching atom pairs in model 0."""
    st = _read_structure(cif_path)
    model = st[0]
    c1 = model[chain1]
    c2 = model[chain2]
    atoms1 = [
        r[atom1][0].pos
        for r in c1
        if r.name == resname1 and atom1 in r and (resnum1 is None or r.seqid.num == resnum1)
    ]
    atoms2 = [
        r[atom2][0].pos
        for r in c2
        if r.name == resname2 and atom2 in r and (resnum2 is None or r.seqid.num == resnum2)
    ]
    if not atoms1 or not atoms2:
        raise AssertionError(
            f"Missing atoms in {cif_path.name}: "
            f"{chain1}:{resname1}({resnum1}):{atom1} ({len(atoms1)}) / "
            f"{chain2}:{resname2}({resnum2}):{atom2} ({len(atoms2)})"
        )
    return min(p1.dist(p2) for p1 in atoms1 for p2 in atoms2)


def check_spec_dir(refold_input_dir: Path) -> Tuple[dict, dict, dict, dict, str]:
    """Load refold spec metadata files from <refold>/input/."""
    spec = json.loads((refold_input_dir / "refold_spec.json").read_text())
    bonds = json.loads((refold_input_dir / "refold_spec_bonds.json").read_text())
    drops = json.loads((refold_input_dir / "refold_spec_drops.json").read_text())
    bond_check = json.loads((refold_input_dir / "refold_spec_bond_check.json").read_text())
    dropped_txt = (refold_input_dir / "dropped_chains.txt").read_text().strip()
    return spec, bonds, drops, bond_check, dropped_txt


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


def _match_design_id(filename: str, design_ids: Sequence[str], engine: str) -> Optional[str]:
    for did in sorted(design_ids, key=len, reverse=True):
        if filename.startswith(f"{engine}_{did}_") or f"_{did}_" in filename or filename.endswith(f"_{did}.cif"):
            return did
    return None


def assert_refold_sample_identity(
    testcase,
    refold_dir: Path,
    engines: Sequence[str],
    complex_binder_chains: Sequence[str],
    min_designs: int = 1,
    min_samples_per_design: int = 1,
) -> None:
    """Assert selected designs match sample_scores rows, paths, and predicted binder sequences."""
    sel_rows = load_tsv(refold_dir / "refold_selection.tsv")
    selected_ids = {r["design_id"] for r in sel_rows if r.get("refold_selection") == "selected"}
    testcase.assertGreaterEqual(
        len(selected_ids),
        min_designs,
        f"Expected at least {min_designs} selected design(s), got {sorted(selected_ids)}",
    )

    binder_fasta_dir = refold_dir / "input" / "binder_fastas"
    binder_fastas = sorted(binder_fasta_dir.glob("*.fasta"))
    testcase.assertEqual({p.stem for p in binder_fastas}, selected_ids, binder_fastas)
    binder_seqs_by_id = {
        p.stem: [seq for _, seq in parse_fasta_entries(p)]
        for p in binder_fastas
    }

    sample_rows = load_tsv(refold_dir / "refold_sample_scores.tsv")
    testcase.assertTrue(sample_rows, "Empty refold_sample_scores.tsv")
    testcase.assertEqual({r["tool"] for r in sample_rows}, set(engines))

    seen_keys = set()
    for engine in engines:
        engine_rows = [r for r in sample_rows if r["tool"] == engine]
        testcase.assertEqual(
            {r["id"] for r in engine_rows},
            selected_ids,
            f"{engine}: sample_scores IDs != selected_ids",
        )
        counts_by_id: Dict[str, int] = {}
        for row in engine_rows:
            did = row["id"]
            counts_by_id[did] = counts_by_id.get(did, 0) + 1
            batch = row.get("batch", "")
            model = row.get("model", "")
            testcase.assertTrue(batch and model and row.get("seed"), row)
            key = (engine, did, batch, model)
            testcase.assertNotIn(key, seen_keys, f"Duplicate sample key {key}")
            seen_keys.add(key)
            testcase.assertIn(did, row.get("pair_id", ""), row)

            pred_rel = row.get("predictions_file", "")
            testcase.assertTrue(pred_rel.startswith("complex/"), row)
            testcase.assertIn(did, pred_rel, row)
            cif_path = refold_dir / "predictions" / pred_rel
            testcase.assertTrue(
                bool(filter_engine_cifs([cif_path], engine)),
                f"{engine}: prediction path {pred_rel} does not match engine prefix",
            )
            testcase.assertTrue(cif_path.exists(), f"Missing {pred_rel}")
            observed_binder = [chain_sequence(cif_path, ch) for ch in complex_binder_chains]
            testcase.assertEqual(observed_binder, binder_seqs_by_id[did], f"{pred_rel}: {did}")
            if "sequence" in row and row["sequence"]:
                testcase.assertEqual(row["sequence"], "".join(binder_seqs_by_id[did]), row)
        for did in selected_ids:
            testcase.assertGreaterEqual(
                counts_by_id.get(did, 0),
                min_samples_per_design,
                f"{engine} design {did}: expected >= {min_samples_per_design} sample(s)",
            )

    monomer_dir = refold_dir / "predictions" / "monomer"
    monomer_cifs = sorted(monomer_dir.glob("*.cif"))
    mono_chains = tuple(chr(ord("A") + i) for i in range(len(complex_binder_chains)))
    selected_list = sorted(selected_ids)
    for engine in engines:
        eng_mono = filter_engine_cifs(monomer_cifs, engine)
        testcase.assertTrue(eng_mono, f"Missing predicted monomer CIFs for {engine}")
        mono_counts: Dict[str, int] = {}
        for cif_path in eng_mono:
            did = _match_design_id(cif_path.name, selected_list, engine)
            testcase.assertIsNotNone(did, f"{cif_path.name} matched no selected design {selected_list}")
            mono_counts[did] = mono_counts.get(did, 0) + 1
            observed_mono = [chain_sequence(cif_path, ch) for ch in mono_chains]
            testcase.assertEqual(observed_mono, binder_seqs_by_id[did], f"{cif_path.name}: {did}")
        testcase.assertEqual(set(mono_counts), selected_ids, f"{engine} monomer designs mismatch")
        for did in selected_ids:
            testcase.assertGreaterEqual(
                mono_counts.get(did, 0),
                min_samples_per_design,
                f"{engine} monomer {did}: expected >= {min_samples_per_design} sample(s)",
            )
