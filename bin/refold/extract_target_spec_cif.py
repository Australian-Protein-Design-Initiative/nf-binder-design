#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = [
#     "gemmi",
# ]
# ///

"""Extract a target-only mmCIF from the original target structure for REFOLD_SPEC.

Matches each design protein target chain against the original mmCIF (exact or unique
contiguous subsequence match with `X` wildcard), crops to the matched residue slice
while keeping original PTMs/modifications, retains explicitly requested non-protein
target chains plus non-water ligands/glycans/ions covalently linked or within 5.0 A
of kept target polymer residues, copies surviving connections, and writes a JSON
provenance report naming entities recovered from the original structure.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import gemmi

log = logging.getLogger(__name__)

_WATER_NAMES = frozenset({"HOH", "WAT", "DOD"})
_NEIGHBOR_RADIUS_A = 5.0
_AA_POLYMERS = (gemmi.PolymerType.PeptideL, gemmi.PolymerType.PeptideD)
_NUC_POLYMERS = (
    gemmi.PolymerType.Dna,
    gemmi.PolymerType.Rna,
    gemmi.PolymerType.DnaRnaHybrid,
)


def _res_one_letter(res: gemmi.Residue) -> str:
    info = gemmi.find_tabulated_residue(res.name)
    code = info.one_letter_code.upper() if info and info.one_letter_code else "X"
    return code if (len(code) == 1 and code.isalpha()) else "X"


def _is_water(res: gemmi.Residue) -> bool:
    return res.entity_type == gemmi.EntityType.Water or res.name.strip().upper() in _WATER_NAMES


def _is_protein_polymer(residues: Sequence[gemmi.Residue]) -> bool:
    if not residues:
        return False
    # Check using gemmi ResidueKind so modified residues like SEP/MSE count as AA.
    aa_count = 0
    for r in residues:
        if r.entity_type == gemmi.EntityType.Polymer:
            info = gemmi.find_tabulated_residue(r.name)
            if info and info.is_amino_acid():
                aa_count += 1
    return aa_count > 0 and aa_count == sum(
        1 for r in residues if r.entity_type == gemmi.EntityType.Polymer
    )


def _seq_match(a: str, b: str) -> bool:
    if len(a) != len(b):
        return False
    return all(x == y or x == "X" or y == "X" for x, y in zip(a, b))


def _unique_subsequence_offset(short: str, long_: str) -> Optional[int]:
    if not short or len(short) > len(long_):
        return None
    hits = [
        i for i in range(len(long_) - len(short) + 1)
        if _seq_match(short, long_[i : i + len(short)])
    ]
    if len(hits) > 1:
        raise ValueError(
            f"Design target sequence ({len(short)} aa) matches {len(hits)} positions "
            f"inside original target chain ({len(long_)} aa); mapping is ambiguous"
        )
    return hits[0] if hits else None


def _chain_polymer_residues(chain: gemmi.Chain) -> List[gemmi.Residue]:
    poly = [r for r in chain if not _is_water(r) and r.entity_type == gemmi.EntityType.Polymer]
    if poly:
        return poly
    # Fallback for PDB designs where entity_type may not be populated on load.
    out = []
    for r in chain:
        if _is_water(r):
            continue
        info = gemmi.find_tabulated_residue(r.name)
        if r.het_flag == "A" or (info and info.is_amino_acid() and r.name != "UNK"):
            if info and (info.is_amino_acid() or info.is_nucleic_acid()):
                out.append(r)
        elif r.name == "UNK" and r.het_flag == "A":
            out.append(r)
    return out


def _is_protein_chain_residues(residues: Sequence[gemmi.Residue]) -> bool:
    if not residues:
        return False
    for r in residues:
        if r.name == "UNK":
            continue
        info = gemmi.find_tabulated_residue(r.name)
        if not info or not info.is_amino_acid():
            return False
    return True


def _res_key(chain_name: str, res: gemmi.Residue) -> Tuple[str, int, str]:
    return (chain_name, int(res.seqid.num), str(res.seqid.icode).strip())


def _non_water_resnames(model: gemmi.Model, exclude_chains: Set[str]) -> Set[str]:
    names: Set[str] = set()
    for ch in model:
        if ch.name in exclude_chains:
            continue
        for res in ch:
            if _is_water(res):
                continue
            info = gemmi.find_tabulated_residue(res.name)
            if info and info.is_standard() and info.is_amino_acid() and res.het_flag == "A":
                continue
            names.add(res.name.strip().upper())
    return names


def extract_target_spec_cif(
    original_path: Path,
    design_path: Path,
    target_chains: Sequence[str],
    binder_chains: Sequence[str],
    out_path: Path,
) -> dict:
    orig_st = gemmi.read_structure(str(original_path))
    if len(orig_st) == 0:
        raise ValueError(f"Original target structure {original_path} has no models")
    orig_st.setup_entities()
    design_st = gemmi.read_structure(str(design_path))
    if len(design_st) == 0:
        raise ValueError(f"Design structure {design_path} has no models")
    design_st.setup_entities()

    orig_m = orig_st[0]
    design_m = design_st[0]

    # Classify requested design target chains as protein vs non-protein.
    design_prot: List[Tuple[str, str]] = []
    design_non_prot_req: List[str] = []
    for cid in target_chains:
        dch = design_m.find_chain(cid)
        if dch is None:
            design_non_prot_req.append(cid)
            continue
        poly = _chain_polymer_residues(dch)
        if poly and _is_protein_chain_residues(poly):
            seq = "".join(_res_one_letter(r) for r in poly)
            design_prot.append((cid, seq))
        else:
            design_non_prot_req.append(cid)

    if not design_prot:
        raise ValueError(
            f"No protein target chains found in {design_path.name} for --target-chains "
            f"{','.join(target_chains)}"
        )

    # Index original protein polymer chains.
    orig_prot: Dict[str, Tuple[gemmi.Chain, List[gemmi.Residue], str]] = {}
    for och in orig_m:
        poly = _chain_polymer_residues(och)
        if poly and _is_protein_chain_residues(poly):
            seq = "".join(_res_one_letter(r) for r in poly)
            orig_prot[och.name] = (och, poly, seq)

    # Match each design target protein chain to a unique slice in the original target.
    # key: orig_chain_name -> list of (design_cid, offset, length)
    used_orig_chains: Set[str] = set()
    kept_poly_slices: List[Tuple[str, int, int, str]] = []  # (orig_cid, off, length, design_cid)

    for dcid, dseq in design_prot:
        matched: Optional[Tuple[str, int]] = None
        # Prefer identical chain ID if it matches cleanly.
        if dcid in orig_prot and dcid not in used_orig_chains:
            _, _, oseq = orig_prot[dcid]
            off = 0 if _seq_match(dseq, oseq) else _unique_subsequence_offset(dseq, oseq)
            if off is not None:
                matched = (dcid, off)
        if matched is None:
            exact_hits = [
                ocid for ocid, (_, _, oseq) in orig_prot.items()
                if ocid not in used_orig_chains and _seq_match(dseq, oseq)
            ]
            if len(exact_hits) == 1:
                matched = (exact_hits[0], 0)
            elif len(exact_hits) > 1:
                raise ValueError(
                    f"Design target chain {dcid} ({len(dseq)} aa) matches multiple original "
                    f"chains ({','.join(exact_hits)}); mapping is ambiguous"
                )
        if matched is None:
            sub_hits: List[Tuple[str, int]] = []
            for ocid, (_, _, oseq) in orig_prot.items():
                if ocid in used_orig_chains:
                    continue
                off = _unique_subsequence_offset(dseq, oseq)
                if off is not None:
                    sub_hits.append((ocid, off))
            if len(sub_hits) == 1:
                matched = sub_hits[0]
            elif len(sub_hits) > 1:
                raise ValueError(
                    f"Design target chain {dcid} ({len(dseq)} aa) matches multiple original "
                    f"chains ({','.join(c for c, _ in sub_hits)}); mapping is ambiguous"
                )
        if matched is None:
            raise ValueError(
                f"Design target chain {dcid} ({len(dseq)} aa) did not match any protein chain "
                f"in original target {original_path.name}"
            )
        ocid, off = matched
        used_orig_chains.add(ocid)
        kept_poly_slices.append((ocid, off, len(dseq), dcid))

    kept_res_keys: Set[Tuple[str, int, str]] = set()
    kept_poly_keys: Set[Tuple[str, int, str]] = set()
    for ocid, off, length, _ in kept_poly_slices:
        _, poly, _ = orig_prot[ocid]
        for res in poly[off : off + length]:
            rk = _res_key(ocid, res)
            kept_res_keys.add(rk)
            kept_poly_keys.add(rk)

    # Explicitly requested non-protein target chains must exist in the original target.
    kept_extra_chains: Set[str] = set()
    for cid in design_non_prot_req:
        och = orig_m.find_chain(cid)
        if och is None:
            raise ValueError(
                f"Requested non-protein target chain {cid} was not found in original target "
                f"{original_path.name}"
            )
        non_water = [r for r in och if not _is_water(r)]
        if not non_water:
            raise ValueError(
                f"Requested non-protein target chain {cid} has no non-water residues in "
                f"{original_path.name}"
            )
        kept_extra_chains.add(cid)
        for r in non_water:
            kept_res_keys.add(_res_key(cid, r))

    # Build lookup from subchain_id -> list of (chain_name, residue) for non-water
    # non-polymer / branched subchains (plus any residues not already kept).
    non_poly_groups: Dict[Tuple[str, str], List[Tuple[str, gemmi.Residue]]] = {}
    res_to_group: Dict[Tuple[str, int, str], Tuple[str, str]] = {}
    for och in orig_m:
        for res in och:
            if _is_water(res):
                continue
            rk = _res_key(och.name, res)
            if rk in kept_poly_keys:
                continue
            if och.name in used_orig_chains and res.entity_type == gemmi.EntityType.Polymer:
                # Cropped-out flanking residues of a kept target protein chain.
                continue
            if res.entity_type == gemmi.EntityType.Polymer and och.name not in kept_extra_chains:
                # Unrequested polymer chain (e.g. unrelated protein or nucleic acid).
                continue
            sub_id = res.subchain or f"{och.name}:{res.seqid.num}"
            grp = (och.name, sub_id)
            non_poly_groups.setdefault(grp, []).append((och.name, res))
            res_to_group[rk] = grp

    # Mark groups covalently linked to any kept residue (transitive across glycans).
    kept_groups: Set[Tuple[str, str]] = set()
    for grp, items in non_poly_groups.items():
        if any(_res_key(cn, r) in kept_res_keys for cn, r in items):
            kept_groups.add(grp)

    adj_groups: Dict[Tuple[str, str], Set[Tuple[str, str]]] = {}
    for conn in orig_st.connections:
        p1 = conn.partner1
        p2 = conn.partner2
        k1 = (p1.chain_name, int(p1.res_id.seqid.num), str(p1.res_id.seqid.icode).strip())
        k2 = (p2.chain_name, int(p2.res_id.seqid.num), str(p2.res_id.seqid.icode).strip())
        g1 = res_to_group.get(k1)
        g2 = res_to_group.get(k2)
        if k1 in kept_res_keys and g2 is not None:
            kept_groups.add(g2)
        if k2 in kept_res_keys and g1 is not None:
            kept_groups.add(g1)
        if g1 is not None and g2 is not None and g1 != g2:
            adj_groups.setdefault(g1, set()).add(g2)
            adj_groups.setdefault(g2, set()).add(g1)

    # Also keep non-polymer/branched groups within 5.0 A of any kept target polymer residue.
    ns = gemmi.NeighborSearch(orig_m, orig_st.cell, _NEIGHBOR_RADIUS_A).populate()
    for ocid, off, length, _ in kept_poly_slices:
        _, poly, _ = orig_prot[ocid]
        for res in poly[off : off + length]:
            for atom in res:
                for mark in ns.find_atoms(atom.pos, "\0", radius=_NEIGHBOR_RADIUS_A):
                    cra = mark.to_cra(orig_m)
                    rk = _res_key(cra.chain.name, cra.residue)
                    grp = res_to_group.get(rk)
                    if grp is not None:
                        kept_groups.add(grp)

    # Transitively include groups covalently bonded to newly retained groups.
    queue = list(kept_groups)
    while queue:
        cur = queue.pop()
        for nxt in adj_groups.get(cur, ()):
            if nxt not in kept_groups:
                kept_groups.add(nxt)
                queue.append(nxt)

    for grp in kept_groups:
        for cn, r in non_poly_groups[grp]:
            kept_res_keys.add(_res_key(cn, r))

    # Build the target-only output structure preserving original coordinates/subchains.
    out_st = gemmi.Structure()
    out_st.name = out_path.stem
    out_st.cell = orig_st.cell
    out_st.spacegroup_hm = orig_st.spacegroup_hm
    out_m = gemmi.Model("1")
    for och in orig_m:
        kept_res = [r for r in och if _res_key(och.name, r) in kept_res_keys]
        if not kept_res:
            continue
        new_ch = gemmi.Chain(och.name)
        for r in kept_res:
            new_ch.add_residue(r.clone())
        out_m.add_chain(new_ch)
    out_st.add_model(out_m)

    for conn in orig_st.connections:
        p1 = conn.partner1
        p2 = conn.partner2
        k1 = (p1.chain_name, int(p1.res_id.seqid.num), str(p1.res_id.seqid.icode).strip())
        k2 = (p2.chain_name, int(p2.res_id.seqid.num), str(p2.res_id.seqid.icode).strip())
        if k1 in kept_res_keys and k2 in kept_res_keys:
            out_st.connections.append(conn)

    out_st.setup_entities()
    out_st.assign_label_seq_id(force=True)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_st.make_mmcif_document().write_file(str(out_path))

    design_non_prot_names = _non_water_resnames(design_m, set(binder_chains))
    extracted_non_prot_names = _non_water_resnames(out_m, set())
    recovered = sorted(extracted_non_prot_names - design_non_prot_names)

    kept_non_poly_chains = sorted({cn for cn, _ in kept_groups})
    report = {
        "target_source": "original_target",
        "original_file": original_path.name,
        "design_file": design_path.name,
        "kept_polymer_chains": [ocid for ocid, _, _, _ in kept_poly_slices],
        "chain_mapping": {dcid: ocid for ocid, _, _, dcid in kept_poly_slices},
        "kept_non_polymer_chains": kept_non_poly_chains,
        "recovered_from_original": recovered,
        "n_connections": len(out_st.connections),
    }
    if recovered:
        log.info(
            "Recovered entity(ies) from original target %s absent from design %s: %s",
            original_path.name,
            design_path.name,
            ", ".join(recovered),
        )
    return report


def main() -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", required=True, type=Path, help="Original target mmCIF")
    parser.add_argument("--design", required=True, type=Path, help="Representative design structure (mmCIF/PDB)")
    parser.add_argument("--target-chains", required=True, help="Comma-separated target chain ID(s) in the design")
    parser.add_argument("--binder-chains", default="", help="Comma-separated binder chain ID(s) in the design")
    parser.add_argument("-o", "--output", required=True, type=Path, help="Output target-only mmCIF")
    parser.add_argument("--source-report", type=Path, default=None, help="Optional JSON source provenance report")
    args = parser.parse_args()

    target_chains = [c.strip() for c in args.target_chains.split(",") if c.strip()]
    binder_chains = [c.strip() for c in args.binder_chains.split(",") if c.strip()]
    if not target_chains:
        log.error("--target-chains is empty")
        return 1

    try:
        report = extract_target_spec_cif(
            original_path=args.original,
            design_path=args.design,
            target_chains=target_chains,
            binder_chains=binder_chains,
            out_path=args.output,
        )
    except ValueError as exc:
        log.error("%s", exc)
        return 1

    if args.source_report is not None:
        args.source_report.write_text(json.dumps(report, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
