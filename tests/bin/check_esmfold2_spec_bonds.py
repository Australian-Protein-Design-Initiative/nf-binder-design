#!/usr/bin/env python
"""Check that bin/fold/fold_spec.py's bonds resolve to the atoms ESMFold2 thinks they are.

`CovalentBond` takes 0-based indices into a residue's *tokenised* atom list rather
than atom names, and that list is neither the CCD's nor the same for every residue:
a standard protein residue uses `PROTEIN_HEAVY_ATOMS`, a CCD residue in a bonded
chain has its leaving atoms removed. `resolve_covalent_bonds` gets the index by
tokenising the input and reading the names back, so the one thing that can go
wrong is the tokenised input it probes with differing from the one that is folded.
This runs both and compares the atom each index lands on with the name asked for.

Needs the esmfold2 image, so it is not part of the pytest suite:

    apptainer exec --no-home \\
        -B "$PWD:/src" "$ESMFOLD2_IMG" python3 /src/tests/bin/check_esmfold2_spec_bonds.py
"""

import json
import logging
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin" / "fold"))

logging.basicConfig(level=logging.WARNING, stream=sys.stderr)

from fold_spec import build_overlay  # noqa: E402
from run_esmfold2 import resolve_covalent_bonds  # noqa: E402

# A glycosylated three-chain target: two N-glycans on chain A at the asparagines
# a real 6XNG design carries them on, a third on chain D, a disulphide inside
# chain A, and the intra-glycan bonds that hold each tree together. Plus a zinc, a
# DNA chain and an RNA chain, none of which a protein FASTA could express either.
TARGET_A = "MNYTFRCLQMSSFANRCLQMAAGGKKLLEENNQQWWYYFFNVTSAAGGKKLLEENNQQWWYYFFCC"
TARGET_D = "GGSAWETRQKLPDENFTGHIKLMAAGGKKLLEENNQQWWYYFFVVTTSSRRPPDDEEGGHHIIKKLL"
BINDER = "PPPEEELLLKKKAAAVVVWWWYYYFFFGGGSSSTTT"

SPEC = {
    "sequences": [
        {"protein": {"id": "A", "sequence": TARGET_A}},
        {"protein": {"id": "B", "sequence": "MGSSHHHHHHSSGLVPRGSHM"}},
        {"protein": {"id": "D", "sequence": TARGET_D}},
        {"ligand": {"id": "E", "ccdCodes": ["NAG", "NAG", "BMA"]}},
        {"ligand": {"id": "F", "ccdCodes": ["NAG", "NAG"]}},
        {"ligand": {"id": "G", "ccdCodes": ["NAG"]}},
        {"ligand": {"id": "H", "ccdCodes": ["ZN"]}},
        {"dna": {"id": "I", "sequence": "GATTACAGATTACA"}},
        {"rna": {"id": "J", "sequence": "GAUUACAGAUUACA"}},
    ],
    "bondedAtomPairs": [
        [["A", 2, "ND2"], ["E", 1, "C1"]],      # N-glycan on an asparagine
        [["E", 1, "O4"], ["E", 2, "C1"]],       # and the tree it heads
        [["E", 2, "O4"], ["E", 3, "C1"]],
        [["A", 41, "ND2"], ["F", 1, "C1"]],
        [["F", 1, "O4"], ["F", 2, "C1"]],
        [["D", 15, "ND2"], ["G", 1, "C1"]],
        [["A", 7, "SG"], ["A", 65, "SG"]],      # disulphide, protein to protein
        [["I", 1, "N7"], ["H", 1, "ZN"]],       # a nucleic acid chain, carried not matched
    ],
}


def main() -> int:
    from esm.models.esmfold2 import (
        DNAInput,
        LigandInput,
        ProteinInput,
        RNAInput,
        StructurePredictionInput,
    )
    from esm.models.esmfold2.prepare_input import build_chains_from_input

    overlay = build_overlay(SPEC, [TARGET_A, TARGET_D, BINDER])
    sequences = [
        ProteinInput(id=cid, sequence=seq)
        for cid, seq in zip("ABC", [TARGET_A, TARGET_D, BINDER])
    ]
    nucleic = {"dna": DNAInput, "rna": RNAInput}
    for e in overlay.entities:
        if e.kind == "ligand":
            sequences.append(LigandInput(id=e.chain_id, ccd=e.ccd_codes, smiles=e.smiles))
        else:
            sequences.append(nucleic[e.kind](id=e.chain_id, sequence=e.sequence))
    spi = StructurePredictionInput(sequences=sequences)
    spi.covalent_bonds = resolve_covalent_bonds(spi, overlay.bonds)

    chains, tokens, atoms = build_chains_from_input(spi)
    asym_by_chain = {c.chain_id: c.asym_id for c in chains}
    names_by_residue = {}
    for atom in atoms:
        token = tokens[atom.token_index]
        names_by_residue.setdefault((token.asym_id, token.residue_index), []).append(atom.name)

    failures = 0
    for wanted, resolved in zip(overlay.bonds, spi.covalent_bonds):
        for chain_id, position, name, res_idx, atom_idx in (
            (wanted.chain_id1, wanted.res1, wanted.atom1, resolved.res_idx1, resolved.atom_idx1),
            (wanted.chain_id2, wanted.res2, wanted.atom2, resolved.res_idx2, resolved.atom_idx2),
        ):
            landed = names_by_residue[(asym_by_chain[chain_id], res_idx)][atom_idx]
            if landed != name:
                failures += 1
            print(
                f"{chain_id}:{position}:{name} -> res_idx {res_idx} atom_idx {atom_idx} "
                f"= {landed} [{'ok' if landed == name else 'MISMATCH'}]"
            )

    # The glycans must also have kept their anomeric C1: it is a leaving atom on
    # a free NAG and would be stripped if the chain were not declared bonded.
    nag = names_by_residue[(asym_by_chain["D"], 0)]
    if "C1" not in nag:
        print(f"MISMATCH: the first NAG of chain D has no C1 to bond to: {nag}")
        failures += 1

    # The per-residue atom counts relabel_ligand_residues() splits the written mmCIF
    # on. Chain D is NAG-NAG-BMA, so 14, 14 and 11 atoms with the leaving atoms gone.
    from run_esmfold2 import tokenised_residues  # noqa: E402

    counts = [len(names) for names in tokenised_residues(spi, overlay.bonds)["D"]]
    print(f"chain D residue atom counts: {counts}")
    if counts != [14, 14, 11]:
        print("MISMATCH: expected [14, 14, 11] for NAG-NAG-BMA with leaving atoms gone")
        failures += 1

    print(json.dumps({"bonds": len(overlay.bonds), "failures": failures}))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
