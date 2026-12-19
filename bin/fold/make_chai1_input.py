#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# ///

"""
Chai-1 input FASTA and covalent-bond restraints, from a pair FASTA plus a folding spec.

Chai-1 reads one FASTA whose records are typed by header - `>protein|`, `>dna|`,
`>rna|`, `>ligand|`, `>glycan|` - and takes covalent bonds in a separate
restraints CSV. This writes both, mapping the spec's entities onto the entity
types Chai-1 actually has:

  - Modified residues go inline in the polymer sequence as `(CCD)`, which is what
    upstream's own documentation calls for. Bond restraints are explicitly NOT
    for residues that already have a CCD code.
  - Multi-residue CCD entities (an N-glycan) become `>glycan|`, whose string
    syntax `NAG(4-1 NAG(4-1 BMA))` is the only way Chai-1 can express bonds
    *within* an entity. The `4-1` is the spec's own O4 -> C1 bonded atom pair.
  - A single CCD that is a sugar also becomes `>glycan|`, so the output mmCIF
    labels it a saccharide.
  - Any other single CCD - a free ligand, an ion - is converted to SMILES from
    the component dictionary and written as `>ligand|`. `>glycan|` would fold it
    correctly (the parser is CCD-generic and its leaving-atom pass only touches
    atoms in declared bonds) but would label it a saccharide in the output mmCIF.
  - The exception is a non-sugar CCD that IS covalently bonded. `>glycan|` is the
    only entity type whose atoms are eligible for leaving-atom removal
    (`_infer_CO_bonds_within_glycan` returns nothing for any other type), and a
    SMILES ligand would need its leaving atoms stripped by hand. Those take
    `>glycan|` and a warning about the mmCIF label.

This runs in nf-binder-design-utils rather than the Chai-1 image: the CCD ->
SMILES conversion needs biotite's component dictionary and rdkit, and the Chai-1
image has neither. bin/fold/run_chai1.py consumes what this writes.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from ccd_chem import ccd_to_smiles, is_known_ccd, is_saccharide
from fold_spec import CarriedEntity, Overlay, SpecBond, build_overlay, parse_chain_list
from make_af3_input import CHAIN_IDS, parse_fasta_records

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
log = logging.getLogger(__name__)

RESTRAINT_COLUMNS = (
    "chainA,res_idxA,chainB,res_idxB,connection_type,confidence,"
    "min_distance_angstrom,max_distance_angstrom,comment,restraint_id"
)

# chai_lab/data/parsing/glycans.py reads CCD codes in fixed three-character chunks,
# so the five-character extended codes cannot be written as a glycan.
CCD_CODE_LEN = 3


class Unsupported(ValueError):
    """An entity Chai-1 has no way to represent."""


def sequence_with_mods(sequence: str, mods: Optional[Sequence[Tuple[int, str]]]) -> str:
    """Polymer sequence with `(CCD)` in place of each modified residue's parent letter."""
    if not mods:
        return sequence
    chars: List[str] = list(sequence)
    for pos, code in mods:
        if not 1 <= pos <= len(chars):
            raise Unsupported(f"modification at position {pos} is outside a {len(chars)}-residue chain")
        chars[pos - 1] = f"({code})"
    return "".join(chars)


def _glycosidic_link(atom1: str, atom2: str) -> Tuple[int, int]:
    """(parent O number, child C number) for an O-glycosidic bond, either way round."""
    src, dst = (atom1, atom2)
    if src[:1] == "C" and dst[:1] == "O":
        src, dst = dst, src
    if src[:1] != "O" or dst[:1] != "C" or not src[1:].isdigit() or not dst[1:].isdigit():
        raise Unsupported(
            f"bond {atom1}-{atom2} is not an O-glycosidic link; Chai-1's glycan "
            f"syntax can only express O<n> -> C<m>"
        )
    return int(src[1:]), int(dst[1:])


def _glycan_string_with_order(
    ccd_codes: Sequence[str], intra_bonds: Sequence[Tuple[int, str, int, str]]
) -> Tuple[str, Dict[int, int]]:
    """Serialise CCD residues and return (glycan_string, old_1based_idx -> emitted_1based_idx).

    `intra_bonds` are (residue1, atom1, residue2, atom2) with 1-based residue
    positions inside this entity, as the spec's bondedAtomPairs give them.
    """
    for code in ccd_codes:
        if len(code) != CCD_CODE_LEN:
            raise Unsupported(f"CCD code {code!r} is not {CCD_CODE_LEN} characters")

    n = len(ccd_codes)
    children: Dict[int, List[Tuple[int, int, int]]] = {i: [] for i in range(1, n + 1)}
    parent: Dict[int, int] = {}
    for res1, atom1, res2, atom2 in intra_bonds:
        src_num, dst_num = _glycosidic_link(atom1, atom2)
        # The O donor is the parent; _glycosidic_link may have swapped the pair.
        parent_res, child_res = (res1, res2) if atom1[:1].upper() == "O" else (res2, res1)
        if not (1 <= parent_res <= n and 1 <= child_res <= n):
            raise Unsupported(f"bond references residue outside the {n}-residue entity")
        if child_res in parent:
            raise Unsupported(f"residue {child_res} has more than one parent sugar")
        parent[child_res] = parent_res
        children[parent_res].append((src_num, dst_num, child_res))

    roots = [i for i in range(1, n + 1) if i not in parent]
    if len(roots) != 1:
        raise Unsupported(
            f"{len(roots)} unbonded residue(s) in a {n}-residue entity; Chai-1's glycan "
            f"syntax needs exactly one root"
        )

    seen: set = set()
    order: Dict[int, int] = {}

    def emit(res: int) -> str:
        if res in seen:
            raise Unsupported("the bonds between these residues form a cycle")
        seen.add(res)
        order[res] = len(order) + 1
        out = ccd_codes[res - 1]
        for src_num, dst_num, child in sorted(children[res]):
            out += f"({src_num}-{dst_num} {emit(child)})"
        return out

    text = emit(roots[0])
    if len(seen) != n:
        raise Unsupported(f"only {len(seen)} of {n} residues are reachable from the root")
    return text, order


def glycan_string(ccd_codes: Sequence[str], intra_bonds: Sequence[Tuple[int, str, int, str]]) -> str:
    """Serialise CCD residues and their internal bonds as Chai-1's glycan string."""
    text, _ = _glycan_string_with_order(ccd_codes, intra_bonds)
    return text


def _entity_record(
    entity: CarriedEntity,
    intra_bonds: Sequence[Tuple[int, str, int, str]],
    is_bonded: bool,
) -> Tuple[str, str, Dict[int, int]]:
    """(header entity type, sequence text, old_res_idx -> emitted_res_idx) for one entity."""
    if entity.kind in ("dna", "rna"):
        return entity.kind, sequence_with_mods(entity.sequence or "", entity.modifications), {}

    if entity.smiles:
        if is_bonded:
            raise Unsupported("Chai-1 cannot express covalent bonds on SMILES ligands")
        return "ligand", entity.smiles, {}

    codes = list(entity.ccd_codes or [])
    if not codes:
        raise Unsupported("ligand entity has neither ccdCodes nor smiles")

    if len(codes) > 1 or is_saccharide(codes[0]):
        text, order = _glycan_string_with_order(codes, intra_bonds)
        return "glycan", text, order

    if is_bonded:
        log.warning(
            "chain %s (%s) is a covalently bonded non-sugar, so it is written as a "
            "Chai-1 glycan to get its leaving atoms dropped; the output mmCIF will "
            "label it a saccharide",
            entity.chain_id,
            codes[0],
        )
        text, order = _glycan_string_with_order(codes, intra_bonds)
        return "glycan", text, order

    if not is_known_ccd(codes[0]):
        raise Unsupported(f"{codes[0]} is not in the component dictionary")
    smiles = ccd_to_smiles(codes[0])
    if not smiles:
        raise Unsupported(f"no SMILES could be built for {codes[0]}")
    log.info("chain %s: %s written as SMILES %s", entity.chain_id, codes[0], smiles)
    return "ligand", smiles, {}


def _res_token(
    chain_id: str,
    res: int,
    polymer_sequences: Dict[str, str],
    modified_positions: Optional[Dict[str, set]] = None,
) -> str:
    """Chai-1's `<residue letter><1-based index>` restraint token."""
    seq = polymer_sequences.get(chain_id)
    if seq is not None:
        if not 1 <= res <= len(seq):
            raise Unsupported(f"bond references residue {res} of a {len(seq)}-residue chain {chain_id}")
        # Chai-1 encodes inline modified residues (CCD) as X in AllAtomEntityData.sequence.
        letter = "X" if (modified_positions and res in modified_positions.get(chain_id, set())) else seq[res - 1]
        return f"{letter}{res}"
    # Non-polymer side. Chai-1 takes the position from res_idx[1:] and the leading
    # character as a residue name it only uses for polymers, so residue 1 is the
    # empty string (as upstream's own examples write it) and deeper residues need
    # a filler character in front of the index.
    return "" if res == 1 else f"X{res}"


def make_chai1_input(
    fasta_path: Path,
    spec_path: Optional[Path] = None,
    on_unsupported: str = "error",
    n_target_chains: Optional[int] = None,
    spec_binder_chains: Optional[Sequence[str]] = None,
) -> Tuple[str, Optional[str], List[str], Dict[str, str]]:
    """(FASTA text, restraints CSV text or None, omissions by spec ID, chain -> CCD).

    The last is the chains written as `>ligand|` SMILES because their CCD code had
    nowhere else to go. Chai-1 names such a residue LIG, so run_chai1.py puts the
    code back into the predicted mmCIF.
    """
    sequences = parse_fasta_records(fasta_path)
    if not sequences:
        raise ValueError(f"No FASTA records found in {fasta_path}")
    if len(sequences) > len(CHAIN_IDS):
        raise ValueError(f"{len(sequences)} chains exceeds the {len(CHAIN_IDS)} supported")

    overlay = Overlay()
    if spec_path is not None and spec_path.exists() and spec_path.stat().st_size > 0:
        overlay = build_overlay(
            json.loads(spec_path.read_text()),
            sequences,
            n_target_chains=n_target_chains,
            spec_binder_chains=spec_binder_chains,
            require_target_match=True,
            on_unsupported=on_unsupported,
        )

    protein_sequences = {CHAIN_IDS[i]: seq for i, seq in enumerate(sequences)}
    nucleic_chains = {e.chain_id for e in overlay.entities if e.kind in ("dna", "rna")}

    # Bonds inside one carried entity build its glycan string; bonds between
    # chains become restraints. A protein's own crosslink is neither - Chai-1 was
    # not trained on intra-chain bonds, and upstream says so. Nucleic-acid bonds
    # cannot be represented either because Chai-1's bond resolver maps restraint
    # residue letters through amino-acid restype_1to3.
    intra: Dict[str, List[Tuple[int, str, int, str]]] = {}
    inter: List[SpecBond] = []
    dropped: List[str] = []
    dropped_run_ids = set()
    spec_ids = {run: source for source, run in overlay.chain_map.items()}

    def bond_label(bond: SpecBond) -> str:
        first = spec_ids[bond.chain_id1]
        second = spec_ids[bond.chain_id2]
        end = str(bond.res2) if first == second else f"{second}:{bond.res2}"
        return f"{first}:{bond.res1}-{end}"

    for bond in overlay.bonds:
        if bond.chain_id1 in nucleic_chains or bond.chain_id2 in nucleic_chains:
            same_chain = bond.chain_id1 == bond.chain_id2
            end2 = f"{bond.res2}:{bond.atom2}" if same_chain else f"{bond.chain_id2}:{bond.res2}:{bond.atom2}"
            msg = (
                f"Chai-1 cannot represent nucleic-acid covalent bond {bond.chain_id1}:{bond.res1}:{bond.atom1}"
                f"--{end2} (Chai-1's bond parser resolves residue "
                "letters through amino-acid restype_1to3). Pass --drop_unsupported_entities "
                "(or --refold_drop_unsupported_entities) to drop it and fold the rest."
            )
            if on_unsupported == "error":
                raise ValueError(msg)
            log.warning("%s (dropping bond)", msg)
            dropped.append(bond_label(bond))
            continue
        if bond.chain_id1 == bond.chain_id2:
            if bond.chain_id1 in protein_sequences:
                msg = (
                    f"Chai-1 cannot represent intra-protein covalent bond on chain {bond.chain_id1} "
                    f"({bond.res1}:{bond.atom1}--{bond.res2}:{bond.atom2}). "
                    "Pass --drop_unsupported_entities (or --refold_drop_unsupported_entities) "
                    "to drop it and fold the rest."
                )
                if on_unsupported == "error":
                    raise ValueError(msg)
                log.warning("%s (dropping bond)", msg)
                dropped.append(bond_label(bond))
                continue
            intra.setdefault(bond.chain_id1, []).append((bond.res1, bond.atom1, bond.res2, bond.atom2))
        else:
            inter.append(bond)

    bonded_chains = {b.chain_id1 for b in inter} | {b.chain_id2 for b in inter}

    records: List[Tuple[str, str, str]] = []
    ligand_names: Dict[str, str] = {}
    # Chai-1 assigns chain letters strictly by FASTA record position, not by name=.
    # Track orig_cid -> emitted_cid and glycan DFS old_res -> emitted_res so dropping
    # an entity or reordering a glycan never shifts restraints or ligand renames.
    emitted_chain: Dict[str, str] = {}
    glycan_res_map: Dict[str, Dict[int, int]] = {}
    polymer_sequences: Dict[str, str] = {}
    modified_positions: Dict[str, set] = {}

    for i, seq in enumerate(sequences):
        cid = CHAIN_IDS[i]
        emitted_chain[cid] = cid
        polymer_sequences[cid] = seq
        if cid in overlay.modifications:
            modified_positions[cid] = {pos for pos, _ in overlay.modifications[cid]}
        records.append(("protein", cid, sequence_with_mods(seq, overlay.modifications.get(cid))))

    for entity in overlay.entities:
        try:
            kind, text, res_order = _entity_record(
                entity, intra.get(entity.chain_id, []), entity.chain_id in bonded_chains
            )
        except Unsupported as exc:
            msg = f"Chai-1 cannot represent chain {entity.chain_id}: {exc}"
            if on_unsupported == "error":
                raise ValueError(
                    msg + ". Pass --drop_unsupported_entities (or --refold_drop_unsupported_entities) "
                    + "to drop it and fold the rest."
                ) from exc
            log.warning("%s (dropping the chain)", msg)
            dropped_run_ids.add(entity.chain_id)
            dropped.append(entity.spec_chain_id)
            continue
        if len(records) >= len(CHAIN_IDS):
            raise ValueError(f"More than {len(CHAIN_IDS)} chains exceeds Chai-1 chain ID limit")
        out_cid = CHAIN_IDS[len(records)]
        emitted_chain[entity.chain_id] = out_cid
        if res_order:
            glycan_res_map[entity.chain_id] = res_order
        if kind in ("dna", "rna") and entity.sequence:
            polymer_sequences[out_cid] = entity.sequence
            if entity.modifications:
                modified_positions[out_cid] = {pos for pos, _ in entity.modifications}
        if kind == "ligand" and entity.ccd_codes:
            ligand_names[out_cid] = entity.ccd_codes[0]
        records.append((kind, out_cid, text))

    fasta_text = "".join(f">{kind}|name={cid}\n{text}\n" for kind, cid, text in records)

    rows = []
    for n, bond in enumerate(inter, start=1):
        if bond.chain_id1 in dropped_run_ids or bond.chain_id2 in dropped_run_ids:
            log.info("dropping bond %s-%s, whose chain was dropped", bond.chain_id1, bond.chain_id2)
            continue
        out_c1 = emitted_chain.get(bond.chain_id1, bond.chain_id1)
        out_c2 = emitted_chain.get(bond.chain_id2, bond.chain_id2)
        out_r1 = glycan_res_map.get(bond.chain_id1, {}).get(bond.res1, bond.res1)
        out_r2 = glycan_res_map.get(bond.chain_id2, {}).get(bond.res2, bond.res2)
        try:
            token1 = _res_token(out_c1, out_r1, polymer_sequences, modified_positions)
            token2 = _res_token(out_c2, out_r2, polymer_sequences, modified_positions)
        except Unsupported as exc:
            if on_unsupported == "error":
                raise ValueError(f"Chai-1 cannot express a bond: {exc}") from exc
            log.warning("dropping a bond Chai-1 cannot express: %s", exc)
            dropped.append(bond_label(bond))
            continue
        rows.append(
            f"{out_c1},{token1}@{bond.atom1},{out_c2},{token2}@{bond.atom2},"
            f"covalent,1.0,0.0,0.0,fold_spec,bond{n}"
        )

    restraints_text = RESTRAINT_COLUMNS + "\n" + "".join(r + "\n" for r in rows) if rows else None
    log.info(
        "Chai-1 input: %d record(s) (%d protein, %d carried), %d restraint(s), %d dropped",
        len(records), len(sequences), len(records) - len(sequences), len(rows), len(dropped),
    )
    return fasta_text, restraints_text, dropped, ligand_names


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--fasta", required=True, type=Path, help="Pair FASTA; one record per protein chain.")
    p.add_argument("--spec", type=Path, help="AlphaFold3-style folding spec JSON (REFOLD_SPEC/FOLD_SPEC).")
    p.add_argument(
        "--on-unsupported",
        choices=("error", "drop"),
        default="error",
        help="What to do with an entity Chai-1 cannot represent (default: error).",
    )
    p.add_argument("-o", "--output", type=Path, default=Path("chai_input.fasta"))
    p.add_argument("--restraints-output", type=Path, default=Path("chai_bonds.restraints"))
    p.add_argument("--dropped-output", type=Path, help="Write omitted chains and bonds by spec chain ID, one per line.")
    p.add_argument(
        "--ligand-names-output",
        type=Path,
        default=Path("chai_ligand_names.json"),
        help="JSON {chain id: CCD code} for the ligands written as SMILES.",
    )
    p.add_argument("--n-target-chains", dest="n_target_chains", type=int, default=None,
                   help="Number of leading target protein chains in --fasta when disambiguating spec chain roles")
    p.add_argument("--spec-binder-chains", dest="spec_binder_chains", default=None,
                   help="Comma-separated binder chain ID(s) in --spec (empty string for target-only specs)")
    args = p.parse_args()

    fasta_text, restraints_text, dropped, ligand_names = make_chai1_input(
        args.fasta,
        args.spec,
        args.on_unsupported,
        n_target_chains=args.n_target_chains,
        spec_binder_chains=parse_chain_list(args.spec_binder_chains),
    )
    args.output.write_text(fasta_text)
    if restraints_text:
        args.restraints_output.write_text(restraints_text)
    if args.dropped_output:
        args.dropped_output.write_text("".join(c + "\n" for c in dropped))
    args.ligand_names_output.write_text(json.dumps(ligand_names, indent=2) if ligand_names else "")
    return 0


if __name__ == "__main__":
    sys.exit(main())
