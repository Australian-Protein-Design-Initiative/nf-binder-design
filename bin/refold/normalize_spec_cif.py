#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
# ]
# ///

"""
Normalize missing or inconsistent entity tables in mmCIFs before pxm gen-input.

Clean CIFs whose _entity and _entity_poly already agree with _atom_site are
copied unchanged so crystallographic annotations such as _struct_conn and
author/label numbering stay intact. Minimal CIFs (e.g. RosettaFold3) or
corrupted entity groupings (e.g. mixed polymer types or mismatched subchain
sequences under one entity) are rebuilt cleanly with gemmi.
"""

import argparse
import gzip
import logging
import shutil
import sys
from pathlib import Path
from typing import Optional

import gemmi

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
log = logging.getLogger(__name__)


def _is_subsequence(observed: list[str], full: list[str]) -> bool:
    """True when `observed` residue names appear in order inside `full`."""
    it = iter(full)
    return all(res in it for res in observed)


def _rebuild_reason(st: gemmi.Structure) -> Optional[str]:
    if not st.entities:
        return "no entities in structure"
    if len(st) == 0:
        return None
    subchains = {sc.subchain_id(): sc for ch in st[0] for sc in ch.subchains()}
    covered_subchains = {sid for ent in st.entities for sid in ent.subchains}
    orphans = [sid for sid in subchains if sid not in covered_subchains]
    if orphans:
        return f"subchains not listed in any entity: {', '.join(sorted(orphans))}"
    for ent in st.entities:
        if ent.entity_type != gemmi.EntityType.Polymer:
            continue
        full_seq = [gemmi.Entity.first_mon(m) for m in ent.full_sequence] if ent.full_sequence else []
        observed_seqs = set()
        for sid in ent.subchains:
            sc = subchains.get(sid)
            if sc is None:
                continue
            poly_type = sc.check_polymer_type()
            if poly_type not in (gemmi.PolymerType.Unknown, ent.polymer_type):
                return f"entity {ent.name} subchain {sid} is {poly_type.name}, expected {ent.polymer_type.name}"
            obs = [r.name for r in sc]
            if full_seq:
                if not _is_subsequence(obs, full_seq):
                    return (
                        f"entity {ent.name} subchain {sid} observed residues do not match "
                        f"declared _entity_poly_seq"
                    )
            else:
                observed_seqs.add(tuple(obs))
        if not full_seq and len(observed_seqs) > 1:
            return f"entity {ent.name} groups subchains with different residue sequences ({len(observed_seqs)} variants)"
    return None


def _copy_uncompressed(in_path: Path, out_path: Path) -> None:
    lower = in_path.name.lower()
    if lower.endswith(".gz"):
        with gzip.open(in_path, "rb") as src, open(out_path, "wb") as dst:
            shutil.copyfileobj(src, dst)
    elif in_path.resolve() != out_path.resolve():
        shutil.copyfile(in_path, out_path)


def normalize_spec_cif(in_path: Path, out_path: Path) -> bool:
    """Copy in_path to out_path (gunzipping .gz) if entity tables are valid, else rebuild entities.

    Returns True when entities were rebuilt, False when copied unchanged.
    """
    lower = in_path.name.lower()
    if lower.endswith(".bcif") or lower.endswith(".bcif.gz"):
        raise ValueError(
            f"BinaryCIF input {in_path.name} is not supported for folding spec generation "
            "(the installed Gemmi release cannot read .bcif); supply an mmCIF (.cif/.cif.gz) file instead."
        )
    st = gemmi.read_structure(str(in_path))
    reason = _rebuild_reason(st)
    if reason is None:
        _copy_uncompressed(in_path, out_path)
        return False

    log.info("Rebuilding mmCIF entities for %s (%s)", in_path, reason)
    # Track chains that already represent a single contiguous subchain (e.g. RFD4
    # multi-sugar glycan chains E/F/G with _struct_conn links) so rebuilding corrupt
    # polymer entities does not fragment a glycan into per-sugar subchains (E, Ex2...).
    single_subchain_chains = set()
    if len(st) > 0:
        for chain in st[0]:
            subs = {res.subchain for res in chain if res.subchain}
            if len(subs) == 1:
                single_subchain_chains.add(chain.name)

    connected_within_chain: dict[str, set[tuple[int, str]]] = {}
    for conn in st.connections:
        if conn.partner1.chain_name == conn.partner2.chain_name:
            ch_name = conn.partner1.chain_name
            connected_within_chain.setdefault(ch_name, set()).add(
                (conn.partner1.res_id.seqid.num, conn.partner1.res_id.seqid.icode)
            )
            connected_within_chain[ch_name].add(
                (conn.partner2.res_id.seqid.num, conn.partner2.res_id.seqid.icode)
            )

    st.entities.clear()
    for model in st:
        for chain in model:
            for res in chain:
                res.entity_id = ""
                res.entity_type = gemmi.EntityType.Unknown
                res.subchain = ""

    st.add_entity_types(overwrite=True)

    # Preserve chain.name as the subchain ID for single-polymer/branched chains,
    # single-residue chains, and multi-residue non-polymer chains whose residues
    # originally formed one subchain or are linked by intra-chain _struct_conn
    # (e.g. N-glycans). Mixed chains (protein + water/ligands) or unlinked
    # multi-ligand chains let gemmi assign distinct subchain IDs.
    for model in st:
        for chain in model:
            etypes = {res.entity_type for res in chain}
            if len(etypes) != 1:
                continue
            etype = next(iter(etypes))
            chain_res_keys = {(res.seqid.num, res.seqid.icode) for res in chain}
            is_connected_glycan = (
                etype == gemmi.EntityType.NonPolymer
                and (
                    chain.name in single_subchain_chains
                    or (chain_res_keys and chain_res_keys.issubset(connected_within_chain.get(chain.name, set())))
                )
            )
            if etype in (gemmi.EntityType.Polymer, gemmi.EntityType.Branched) or len(chain) == 1 or is_connected_glycan:
                for res in chain:
                    res.subchain = chain.name

    st.assign_subchains(force=False)
    st.ensure_entities()
    if len(st) > 0:
        for ent in st.entities:
            if ent.entity_type == gemmi.EntityType.Polymer and not ent.full_sequence and ent.subchains:
                sc = st[0].get_subchain(ent.subchains[0])
                ent.full_sequence = [r.name for r in sc]
    st.deduplicate_entities()
    for idx, ent in enumerate(st.entities, 1):
        ent.name = str(idx)
    st.add_entity_ids(overwrite=True)
    st.assign_label_seq_id(force=True)

    doc = st.make_mmcif_document()
    doc.write_file(str(out_path))
    return True


def extract_auth_to_label_chain_map(cif_path: Path) -> dict[str, str | list[str]]:
    """Map `auth_asym_id` -> `label_asym_id` (str, or list when multi-subchain) in model 0.

    Includes polymer (peptides first, then nucleic acids) and non-water branched /
    non-polymer subchains so callers can translate both protein and ligand/glycan IDs.
    """
    st = gemmi.read_structure(str(cif_path))
    if len(st) == 0:
        return {}
    water_names = {"HOH", "WAT", "DOD"}
    peptide_types = {gemmi.PolymerType.PeptideL, gemmi.PolymerType.PeptideD}
    mapping: dict[str, str | list[str]] = {}
    for chain in st[0]:
        peptides: list[str] = []
        other_poly: list[str] = []
        non_poly: list[str] = []
        for sc in chain.subchains():
            sid = sc.subchain_id()
            if not sid:
                continue
            residues = list(sc)
            if not residues or all(
                r.entity_type == gemmi.EntityType.Water or r.name.strip().upper() in water_names
                for r in residues
            ):
                continue
            ptype = sc.check_polymer_type()
            if ptype in peptide_types:
                if sid not in peptides:
                    peptides.append(sid)
            elif ptype != gemmi.PolymerType.Unknown:
                if sid not in other_poly:
                    other_poly.append(sid)
            else:
                if sid not in non_poly:
                    non_poly.append(sid)
        ordered: list[str] = []
        for sid in peptides + other_poly + non_poly:
            if sid not in ordered:
                ordered.append(sid)
        if len(ordered) == 1:
            mapping[chain.name] = ordered[0]
        elif len(ordered) > 1:
            mapping[chain.name] = ordered
    return mapping


def main() -> None:
    parser = argparse.ArgumentParser(description="Normalize mmCIF entity metadata for pxm gen-input.")
    parser.add_argument("input_cif", type=Path, help="Input structure in mmCIF format.")
    parser.add_argument("output_cif", type=Path, help="Output normalized mmCIF path.")
    parser.add_argument(
        "--chain-map-out",
        type=Path,
        default=None,
        help="Optional JSON output mapping polymer author chain IDs to normalized label_asym_id.",
    )
    args = parser.parse_args()
    normalize_spec_cif(args.input_cif, args.output_cif)
    if args.chain_map_out is not None:
        import json

        chain_map = extract_auth_to_label_chain_map(args.output_cif)
        args.chain_map_out.write_text(json.dumps(chain_map, indent=2) + "\n")


if __name__ == "__main__":
    main()
