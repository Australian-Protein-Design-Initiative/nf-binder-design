#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# ///

"""
Overlay an AlphaFold3 input spec onto a fold input built from a pair FASTA.

`REFOLD_SPEC` writes the whole designed assembly as an AF3 JSON: every polymer
chain, every non-polymer entity (glycans, ligands, ions) and the covalent bonds
between them. The refold itself folds from a pair FASTA, which carries protein
sequences and nothing else. This module is the join: it reads everything the FASTA
could not carry - the non-polymer entities, the nucleic acid chains, the
modifications and the bonds - and expresses it in the fold input's own chain
lettering, so an engine that can carry them gets them.

**The remap is a chain-letter relabel, nothing more.** The spec's residue
positions are 1-based into each chain's own sequence, and `bin/pdb_to_fasta.py`
reads the same residues from the same coordinates in the same order, so a
position means the same thing on both sides. Only the letters differ: the spec is
in the design's lettering, the fold input is in positional lettering.

Chains are matched **by sequence**, not by position. That is what makes the
mapping checkable rather than assumed - a wrong guess shows up as an unmatched
chain instead of a bond on the wrong protein. `X` matches anything on either
side, since a modified or unknown residue is `X` in one file and the parent
letter in the other.

The spec is built from ONE design, so its binder chain matches no other design's
binder and drops out; the fold input supplies the binder. Bonds that touch a
dropped chain are dropped with it and reported - a binder's own disulphide is a
property of that design, not of the run, and cannot be carried to a sibling with
a different sequence.
"""

from __future__ import annotations

import logging
import string
from dataclasses import dataclass, field
from typing import Dict, Iterator, List, Optional, Sequence, Tuple

log = logging.getLogger(__name__)

CHAIN_IDS = string.ascii_uppercase
# Everything a protein FASTA cannot express, and so everything the overlay carries:
# the non-polymer entities, and the nucleic acid chains, which are polymers but not
# protein ones. A protein chain is matched against the FASTA instead.
CARRIED_KEYS = ("ligand", "dna", "rna")


@dataclass
class CarriedEntity:
    """One chain the FASTA could not carry, in the fold input's lettering."""

    chain_id: str
    spec_chain_id: str
    kind: str                           # 'ligand' | 'dna' | 'rna'
    ccd_codes: Optional[List[str]] = None
    smiles: Optional[str] = None
    sequence: Optional[str] = None
    modifications: Optional[List[Tuple[int, str]]] = None


@dataclass
class SpecBond:
    """A covalent bond, in the fold input's lettering. Positions are 1-based."""

    chain_id1: str
    res1: int
    atom1: str
    chain_id2: str
    res2: int
    atom2: str


@dataclass
class Overlay:
    chain_map: Dict[str, str] = field(default_factory=dict)
    entities: List[CarriedEntity] = field(default_factory=list)
    bonds: List[SpecBond] = field(default_factory=list)
    # fold chain id -> [(1-based position, CCD code)]
    modifications: Dict[str, List[Tuple[int, str]]] = field(default_factory=dict)
    dropped_bonds: List[list] = field(default_factory=list)
    unmatched_spec_chains: List[str] = field(default_factory=list)
    unmatched_run_chains: List[str] = field(default_factory=list)

    def __bool__(self) -> bool:
        return bool(self.entities or self.bonds or self.modifications)


def _entity_ids(entity: dict) -> List[str]:
    ids = entity.get("id")
    return [ids] if isinstance(ids, str) else list(ids or [])


def iter_spec_chains(spec: dict) -> Iterator[Tuple[str, str, dict]]:
    """(kind, chain_id, entity) per chain, expanding entities that list several ids."""
    for item in spec.get("sequences", []) or []:
        for kind, entity in item.items():
            for chain_id in _entity_ids(entity):
                yield kind, chain_id, entity


def sequences_match(a: str, b: str) -> bool:
    """Same length and same residues (case-insensitive), with `X` on either side matching anything.

    Rejects all-X placeholder sequences so an unresolved chain never matches an arbitrary protein.
    """
    au, bu = a.upper(), b.upper()
    if len(au) != len(bu) or not au:
        return False
    if set(au) == {"X"} or set(bu) == {"X"}:
        return False
    return all(x == y or "X" in (x, y) for x, y in zip(au, bu))


MIN_SUBSEQUENCE_LEN = 4


def find_subsequence_offset(sub: str, full: str) -> Optional[int]:
    """0-based start of `sub` inside longer `full` (`X` wildcards), or None if absent/ambiguous."""
    if not sub or len(sub) < MIN_SUBSEQUENCE_LEN or len(sub) >= len(full):
        return None
    hits = [
        i
        for i in range(len(full) - len(sub) + 1)
        if sequences_match(sub, full[i : i + len(sub)])
    ]
    if len(hits) > 1:
        log.warning(
            "spec subsequence (%d aa) matched fold sequence (%d aa) at %d positions %s - "
            "skipping ambiguous shift",
            len(sub), len(full), len(hits), hits,
        )
        return None
    return hits[0] if hits else None


def _modifications(entity: dict) -> List[Tuple[int, str]]:
    """(1-based position, CCD code) per modification on a polymer entity.

    AF3 names these per polymer type: ptmPosition/ptmType on a protein,
    basePosition/modificationType on a nucleic acid.
    """
    return [
        (
            int(m.get("ptmPosition", m.get("basePosition"))),
            str(m.get("ptmType", m.get("modificationType"))),
        )
        for m in entity.get("modifications") or []
    ]


def parse_chain_list(val: Optional[str]) -> Optional[List[str]]:
    """Parse a comma-separated chain list CLI option, preserving empty string as [] vs None."""
    if val is None:
        return None
    return [c.strip() for c in val.split(",") if c.strip()]


def build_overlay(
    spec: dict,
    run_sequences: Sequence[str],
    chain_ids: Sequence[str] = CHAIN_IDS,
    n_target_chains: Optional[int] = None,
    spec_binder_chains: Optional[Sequence[str]] = None,
    require_target_match: bool = False,
    on_unsupported: str = "error",
) -> Overlay:
    """Express `spec`'s entities and bonds in the lettering of a fold input.

    `run_sequences` are the fold input's protein chains in record order; they take
    `chain_ids` by position, and everything the FASTA could not carry - the
    non-polymer entities and the nucleic acid chains - takes the ids after them.
    When both `n_target_chains` and `spec_binder_chains` are supplied, target
    run slots (< n_target_chains) only match non-binder spec chains and binder
    run slots (>= n_target_chains) only match binder spec chains.
    When `require_target_match` is True, every non-binder spec protein chain
    must match a fold protein chain.
    """
    proteins = [(cid, ent) for kind, cid, ent in iter_spec_chains(spec) if kind == "protein"]
    carried = [
        (kind, cid, ent) for kind, cid, ent in iter_spec_chains(spec) if kind in CARRIED_KEYS
    ]

    needed = len(run_sequences) + len(carried)
    if needed > len(chain_ids):
        raise ValueError(
            f"{len(run_sequences)} protein chain(s) plus {len(carried)} carried "
            f"entity(ies) is {needed} chains, more than the {len(chain_ids)} available"
        )

    binder_set = set(spec_binder_chains) if spec_binder_chains is not None else None

    def _role_allowed(run_idx: int, spec_id: str) -> bool:
        if n_target_chains is None or binder_set is None:
            return True
        if run_idx < n_target_chains:
            return spec_id not in binder_set
        return spec_id in binder_set

    overlay = Overlay()
    matched: Dict[str, dict] = {}
    exact_matched_spec_ids = set()
    exact_matched_run_ids = set()
    residue_offsets: Dict[str, int] = {}
    still_unmatched_runs: List[Tuple[int, str, str]] = []
    for run_idx, (run_id, sequence) in enumerate(zip(chain_ids, run_sequences)):
        for spec_id, entity in proteins:
            if spec_id in matched or not _role_allowed(run_idx, spec_id):
                continue
            if sequences_match(str(entity.get("sequence", "")), sequence):
                overlay.chain_map[spec_id] = run_id
                matched[spec_id] = entity
                exact_matched_spec_ids.add(spec_id)
                exact_matched_run_ids.add(run_id)
                break
        else:
            still_unmatched_runs.append((run_idx, run_id, sequence))

    # Pass 2: unique subsequence match (--refold_target_fasta extending a cropped construct).
    for run_idx, run_id, sequence in still_unmatched_runs:
        for spec_id, entity in proteins:
            if spec_id in matched or not _role_allowed(run_idx, spec_id):
                continue
            spec_seq = str(entity.get("sequence", ""))
            offset = find_subsequence_offset(spec_seq, sequence)
            if offset is not None:
                overlay.chain_map[spec_id] = run_id
                matched[spec_id] = entity
                residue_offsets[spec_id] = offset
                log.info(
                    "spec chain %s (%d aa) matched inside fold chain %s (%d aa) at offset +%d",
                    spec_id, len(spec_seq), run_id, len(sequence), offset,
                )
                break
        else:
            overlay.unmatched_run_chains.append(run_id)
    overlay.unmatched_spec_chains = [cid for cid, _ in proteins if cid not in matched]

    if require_target_match:
        if binder_set is not None:
            missing_targets = [
                cid for cid, _ in proteins if cid not in binder_set and cid not in matched
            ]
        else:
            missing_targets = list(overlay.unmatched_spec_chains)
        if missing_targets:
            raise ValueError(
                f"Target chain(s) {', '.join(missing_targets)} in the folding spec "
                "did not match any protein chain in the fold input"
            )
        if n_target_chains is not None:
            extra_run_targets = [
                cid for cid in chain_ids[:n_target_chains] if cid in overlay.unmatched_run_chains
            ]
            if extra_run_targets:
                raise ValueError(
                    f"Fold target chain(s) {', '.join(extra_run_targets)} did not match any "
                    "target protein chain in the folding spec"
                )

    for offset, (kind, spec_id, entity) in enumerate(carried):
        chain_id = chain_ids[len(run_sequences) + offset]
        overlay.chain_map[spec_id] = chain_id
        overlay.entities.append(
            CarriedEntity(
                chain_id=chain_id,
                spec_chain_id=spec_id,
                kind=kind,
                ccd_codes=list(entity["ccdCodes"]) if entity.get("ccdCodes") else None,
                smiles=entity.get("smiles"),
                sequence=entity.get("sequence"),
                modifications=_modifications(entity) or None,
            )
        )

    for spec_id, entity in matched.items():
        mods = _modifications(entity)
        if mods:
            shift = residue_offsets.get(spec_id, 0)
            overlay.modifications[overlay.chain_map[spec_id]] = [
                (pos + shift, code) for pos, code in mods
            ]

    for bond in spec.get("bondedAtomPairs", []) or []:
        (c1, r1, a1), (c2, r2, a2) = bond
        if c1 not in overlay.chain_map or c2 not in overlay.chain_map:
            overlay.dropped_bonds.append(bond)
            continue
        overlay.bonds.append(
            SpecBond(
                overlay.chain_map[c1],
                int(r1) + residue_offsets.get(c1, 0),
                str(a1),
                overlay.chain_map[c2],
                int(r2) + residue_offsets.get(c2, 0),
                str(a2),
            )
        )

    if overlay.dropped_bonds and on_unsupported == "error":
        bond_desc = ", ".join(
            f"{b[0][0]}:{b[0][1]}:{b[0][2]}-{b[1][0]}:{b[1][1]}:{b[1][2]}"
            for b in overlay.dropped_bonds
        )
        raise ValueError(
            f"Folding spec bond(s) reference unmatched chain(s) and would be dropped: "
            f"{bond_desc}. Pass --drop_unsupported_entities (or --refold_drop_unsupported_entities) "
            "to omit them and fold the rest."
        )

    _reject_ambiguous_chemistry(
        overlay,
        matched,
        exact_matched_spec_ids,
        exact_matched_run_ids,
        run_sequences,
        chain_ids,
        _role_allowed,
    )
    _report(overlay, proteins, matched, run_sequences, chain_ids, _role_allowed)
    return overlay


def _reject_ambiguous_chemistry(
    overlay: Overlay,
    matched: Dict[str, dict],
    exact_matched_spec_ids: set,
    exact_matched_run_ids: set,
    run_sequences: Sequence[str],
    chain_ids: Sequence[str],
    _role_allowed,
) -> None:
    """Reject identical-sequence matches when PTMs or bonds depend on ambiguous ordering."""
    carried_by_id = {ent.chain_id: ent for ent in overlay.entities}
    run_id_to_idx = {chain_ids[i]: i for i in range(len(run_sequences))}

    def _entity_desc(cid: str) -> tuple:
        ent = carried_by_id.get(cid)
        if ent is not None:
            return (
                "carried",
                ent.kind,
                tuple(ent.ccd_codes or []),
                ent.smiles,
                ent.sequence,
                tuple(ent.modifications or []),
            )
        idx = run_id_to_idx.get(cid)
        if idx is not None:
            return ("protein", run_sequences[idx].upper())
        return ("unknown", cid)

    def _chem_sig(cid: str) -> tuple:
        mods = tuple(sorted(overlay.modifications.get(cid, [])))
        bonds = []
        for b in overlay.bonds:
            if b.chain_id1 == cid and b.chain_id2 == cid:
                pair = tuple(sorted([(b.res1, b.atom1), (b.res2, b.atom2)]))
                bonds.append(("self", pair, None, None))
            elif b.chain_id1 == cid:
                bonds.append(("other", (b.res1, b.atom1), _entity_desc(b.chain_id2), (b.res2, b.atom2)))
            elif b.chain_id2 == cid:
                bonds.append(("other", (b.res2, b.atom2), _entity_desc(b.chain_id1), (b.res1, b.atom1)))
        return mods, tuple(sorted(bonds))

    for spec_id, entity in matched.items():
        run_id = overlay.chain_map[spec_id]
        sig = _chem_sig(run_id)
        if sig == ((), ()):
            continue
        spec_seq = str(entity.get("sequence", ""))
        run_idx = run_id_to_idx[run_id]
        is_exact = spec_id in exact_matched_spec_ids
        for other_idx, other_seq in enumerate(run_sequences):
            if other_idx == run_idx or not _role_allowed(other_idx, spec_id):
                continue
            other_id = chain_ids[other_idx]
            if is_exact:
                alt_matches = sequences_match(spec_seq, other_seq)
            else:
                alt_matches = (
                    other_id not in exact_matched_run_ids
                    and (sequences_match(spec_seq, other_seq) or find_subsequence_offset(spec_seq, other_seq) is not None)
                )
            if alt_matches and _chem_sig(other_id) != sig:
                raise ValueError(
                    f"Ambiguous folding spec assignment: spec chain {spec_id} matched fold "
                    f"chain {run_id}, which carries PTM(s)/bond(s), but role-eligible fold chain "
                    f"{other_id} has a matching sequence and different chemistry. Pass "
                    "--n-target-chains and --spec-binder-chains to disambiguate target vs binder roles."
                )


def _report(overlay: Overlay, proteins, matched, run_sequences, chain_ids, _role_allowed) -> None:
    for spec_id, run_id in sorted(overlay.chain_map.items()):
        log.info("spec chain %s -> fold chain %s", spec_id, run_id)
    if overlay.unmatched_spec_chains:
        log.info(
            "spec chain(s) %s match no chain in this fold input and are left out - "
            "normally the binder of the design the spec was built from",
            ",".join(overlay.unmatched_spec_chains),
        )
    if overlay.dropped_bonds:
        log.warning(
            "%d bond(s) dropped: they touch a chain that is not in this fold input. %s",
            len(overlay.dropped_bonds),
            "; ".join(
                f"{b[0][0]}:{b[0][1]}:{b[0][2]}-{b[1][0]}:{b[1][1]}:{b[1][2]}"
                for b in overlay.dropped_bonds
            ),
        )
    # Identical sequences make the match ambiguous only when another role-eligible
    # fold chain shares the same sequence; skip when role assignment resolved it.
    bonded_or_mod = (
        {b.chain_id1 for b in overlay.bonds}
        | {b.chain_id2 for b in overlay.bonds}
        | set(overlay.modifications.keys())
    )
    run_id_to_idx = {chain_ids[i]: i for i in range(len(run_sequences))}
    ambiguous = sorted(
        {
            overlay.chain_map[cid]
            for cid, e in proteins
            if cid in matched
            and overlay.chain_map[cid] in bonded_or_mod
            and any(
                other_idx != run_id_to_idx[overlay.chain_map[cid]]
                and _role_allowed(other_idx, cid)
                and sequences_match(str(e.get("sequence", "")), run_sequences[other_idx])
                for other_idx in range(len(run_sequences))
            )
        }
    )
    if ambiguous:
        log.warning(
            "chain(s) %s carry a bond or modification and share their sequence with another "
            "chain, so which copy received it is decided by spec order",
            ",".join(ambiguous),
        )
