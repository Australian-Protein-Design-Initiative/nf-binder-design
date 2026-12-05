#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = [
#     "biopython",
# ]
# ///

"""
Turn a directory of binder design complexes into the targets.fasta / binders.fasta
pair that the fold_pulldown machinery takes.

Every design holds the same target, so the target FASTA gets one record per target
polymer chain and the binder FASTA one record per design, named after the design
file. The pulldown then co-folds each design's binder sequence against the whole
target assembly with whichever oracles were selected, and the pairs come back keyed
by the design id.

--target-chain takes a comma-separated list, so a design made against a multi-chain
target refolds against all of it. A requested chain with no amino-acid residues - a
nucleic acid, glycan, ligand or ion, which a FASTA of protein cannot express - is
reported and left out, and target_chains.tsv records which chains made it in, in record
order, so the comparison downstream superimposes on the chains that were actually
folded rather than on the ones that were asked for.

--target-fasta replaces that read-back target with sequences given on the command
line, which is how a design made against a truncated construct is refolded against
the full-length protein. It must hold one record per target polymer chain, in the
same order: the pulldown folds every binder against every target, and one row per
design downstream depends on there being a single target assembly. The design's own
target is still read, and a warning says so when a chain is not a subsequence of the
one supplied - the usual sign that the chain or the construct is not the one the run
assumed.

Chain extraction is delegated to bin/pdb_to_fasta.py, so the chain handling (CIF and
PDB, gzip, non-standard residues) stays in one place. It reads chains from the
coordinates rather than from _entity_poly, which is what keeps it correct on
RFD4-Proteina output - see plans/rfd4-entity-poly-bug-report.md.
"""

from __future__ import annotations

import argparse
import importlib.util
import logging
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, List

_PDB_TO_FASTA = Path(__file__).resolve().parents[1] / "pdb_to_fasta.py"


_pdb_to_fasta = None


def _load_pdb_to_fasta():
    global _pdb_to_fasta
    if _pdb_to_fasta is None:
        spec = importlib.util.spec_from_file_location("pdb_to_fasta", _PDB_TO_FASTA)
        _pdb_to_fasta = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(_pdb_to_fasta)
    return _pdb_to_fasta


def _design_id(path: Path) -> str:
    name = path.name
    for suffix in (".cif.gz", ".pdb.gz", ".cif", ".pdb"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return path.stem


def collect_sequences(
    structures: List[Path], binder_chain: str, target_chains: List[str]
) -> Dict[str, Dict[str, object]]:
    """Return {design_id: {"binder": seq, "targets": {chain: seq}}} per readable design.

    pdb_to_fasta reads amino-acid residues only, so a requested target chain holding
    a nucleic acid, glycan, ligand or ion simply has no entry here. That is reported
    once by target_polymer_chains() rather than per design.
    """
    mod = _load_pdb_to_fasta()
    out: Dict[str, Dict[str, object]] = {}
    wanted = [binder_chain] + list(target_chains)
    for path in structures:
        chains = mod.get_chain_sequences(str(path), wanted)
        design_id = _design_id(path)
        binder = chains.get(binder_chain)
        if not binder:
            logging.warning("%s: no chain %s, skipping", path.name, binder_chain)
            continue
        targets = {c: chains[c] for c in target_chains if chains.get(c)}
        if not targets:
            logging.warning(
                "%s: none of the target chains %s held an amino-acid sequence, skipping",
                path.name,
                ",".join(target_chains),
            )
            continue
        out[design_id] = {"binder": binder, "targets": targets}
    return out


def target_polymer_chains(
    sequences: Dict[str, Dict[str, object]], target_chains: List[str]
) -> List[str]:
    """The requested target chains that any design gave a polymer sequence for, in order.

    A chain that never yields one is a nucleic acid or a non-polymer entity (an
    N-glycan, say). A protein FASTA cannot express it, so it is dropped here -
    loudly, because dropping it silently
    is exactly the failure this work exists to remove. Carrying such entities through
    needs the folding spec; see plans/refold-whole-target-structure.md phase 3.
    """
    present = [
        c for c in target_chains if any(c in v["targets"] for v in sequences.values())
    ]
    missing = [c for c in target_chains if c not in present]
    if missing:
        logging.warning(
            "target chain(s) %s have no amino-acid sequence and are left out of the "
            "refold. A nucleic acid, glycan, ligand or ion cannot be carried in a protein "
            "FASTA, so the refolded complex will not contain it.",
            ",".join(missing),
        )
    return present


def consensus_targets(
    sequences: Dict[str, Dict[str, object]], chains: List[str]
) -> Dict[str, str]:
    """The target sequence shared by the designs, per target chain.

    Preserved contig segments are copied from the input, so every design should carry
    an identical target. A disagreement means the contig did not pin the target the
    way the run assumed, which would make the pulldown fold a target that only some
    designs were built against - so warn loudly and go with the majority.
    """
    out: Dict[str, str] = {}
    for chain in chains:
        counts = Counter(
            v["targets"][chain] for v in sequences.values() if chain in v["targets"]
        )
        if len(counts) > 1:
            logging.warning(
                "designs disagree on the sequence of target chain %s (%d distinct, "
                "lengths %s); using the most common one",
                chain,
                len(counts),
                sorted({len(s) for s in counts}),
            )
        out[chain] = counts.most_common(1)[0][0]
    return out


def read_target_fasta(path: Path, n_chains: int) -> List[str]:
    """The sequences in an external target FASTA, one per target polymer chain.

    The count is checked rather than silently taking the first N: the pulldown folds
    every binder against every target assembly, and a mismatch would either drop a
    chain or pair the binder with a target the designs were never built against.
    """
    records: List[tuple] = []
    name = None
    chunks: List[str] = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks)))
                name = line[1:].split()[0] if len(line) > 1 else ""
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks)))

    records = [(n, s) for n, s in records if s]
    if not records:
        raise SystemExit(f"--target-fasta {path}: no sequence records")
    if len(records) != n_chains:
        raise SystemExit(
            f"--target-fasta {path}: {len(records)} records "
            f"({', '.join(n for n, _ in records[:5])}) for {n_chains} target polymer "
            "chain(s). Give one record per chain, in the same order as --target-chain."
        )
    return [s.upper() for _, s in records]


def write_fasta(path: Path, records: List[tuple]) -> None:
    with open(path, "w") as handle:
        for name, seq in records:
            handle.write(f">{name}\n{seq}\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "structures",
        nargs="+",
        help="Design complexes (.pdb/.cif, optionally gzipped), or directories of them",
    )
    parser.add_argument("--binder-chain", required=True, help="Binder chain id in the design")
    parser.add_argument(
        "--target-chain",
        required=True,
        help="Target chain id(s) in the design, comma-separated for a multi-chain target",
    )
    parser.add_argument(
        "--target-id", default="target", help="Name for the target record [default: target]"
    )
    parser.add_argument(
        "--target-fasta",
        help="FASTA holding the target to fold against, instead of the one read back out "
        "of the designs. One record per target polymer chain, in --target-chain order; "
        "--target-id still names them.",
    )
    parser.add_argument("--targets-out", default="targets.fasta")
    parser.add_argument("--binders-out", default="binders.fasta")
    parser.add_argument(
        "--target-chains-out",
        default="target_chains.tsv",
        help="Design chain id for each targets.fasta record, in record order",
    )
    args = parser.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")

    binder_chains = [c for c in args.binder_chain.split(",") if c]
    if len(binder_chains) != 1:
        raise SystemExit(
            f"--binder-chain {args.binder_chain}: refolding takes exactly one binder "
            "chain. Multi-chain designs are not supported yet "
            "(plans/refold-whole-target-structure.md phase 4)."
        )
    binder_chain = binder_chains[0]
    target_chains = [c for c in args.target_chain.split(",") if c]
    if not target_chains:
        raise SystemExit("--target-chain is empty")

    mod = _load_pdb_to_fasta()
    structures = [Path(p) for p in mod.expand_structure_inputs(args.structures)]
    if not structures:
        logging.error("no structures found in %s", args.structures)
        return 1

    sequences = collect_sequences(structures, binder_chain, target_chains)
    if not sequences:
        logging.error(
            "no design had chain %s and at least one of the target chains %s",
            binder_chain,
            ",".join(target_chains),
        )
        return 1

    polymer_chains = target_polymer_chains(sequences, target_chains)
    design_targets = consensus_targets(sequences, polymer_chains)

    if args.target_fasta:
        target_seqs = read_target_fasta(Path(args.target_fasta), len(polymer_chains))
        for chain, supplied in zip(polymer_chains, target_seqs):
            designed = design_targets[chain]
            if designed not in supplied:
                logging.warning(
                    "--target-fasta record for chain %s (%d residues) does not contain "
                    "the target the designs were built against (%d residues) as a "
                    "subsequence. Refolding will still run, but the binder was not "
                    "designed against this target; check --refold_target_chain and that "
                    "the FASTA is the same protein, in the same chain order.",
                    chain,
                    len(supplied),
                    len(designed),
                )
            else:
                logging.info(
                    "chain %s: refolding against the supplied target (%d residues), which "
                    "contains the designs' own target (%d residues)",
                    chain,
                    len(supplied),
                    len(designed),
                )
    else:
        target_seqs = [design_targets[c] for c in polymer_chains]

    # A single-chain target keeps the bare --target-id as its record name, so the
    # two-chain refold that every existing run does produces the same FASTA as before.
    names = (
        [args.target_id]
        if len(polymer_chains) == 1
        else [f"{args.target_id}_{c}" for c in polymer_chains]
    )
    write_fasta(Path(args.targets_out), list(zip(names, target_seqs)))
    write_fasta(
        Path(args.binders_out),
        [(design_id, sequences[design_id]["binder"]) for design_id in sorted(sequences)],
    )
    with open(args.target_chains_out, "w") as handle:
        handle.write("record_id\tdesign_chain\n")
        for name, chain in zip(names, polymer_chains):
            handle.write(f"{name}\t{chain}\n")
    logging.info(
        "wrote %d binder records against 1 target of %d chain(s): %s",
        len(sequences),
        len(polymer_chains),
        ",".join(polymer_chains),
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
