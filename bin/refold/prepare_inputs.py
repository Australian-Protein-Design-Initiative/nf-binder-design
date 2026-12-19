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
nucleic acid, glycan, ligand or ion, which a FASTA of protein cannot express - is an
error unless --on-unsupported drop says to go on without it, in which case it is named
in dropped_chains.txt so the score rows can be stamped with it. target_chains.tsv
records which chains made it in, in record order, so the comparison downstream
superimposes on the chains that were actually folded rather than on the ones that were
asked for.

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
import json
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
    structures: List[Path], binder_chains: List[str], target_chains: List[str]
) -> Dict[str, Dict[str, object]]:
    """Return {design_id: {"binders": {chain: seq}, "targets": {chain: seq}}} per design.

    pdb_to_fasta reads amino-acid residues only, so a requested target chain holding
    a nucleic acid, glycan, ligand or ion simply has no entry here. That is reported
    once by target_polymer_chains() rather than per design.

    Every requested binder chain must be present. A design missing one is a design of
    a different shape from the rest, and the refold writes one record per binder chain
    per design: letting it through would shift every later chain letter by one.
    """
    mod = _load_pdb_to_fasta()
    out: Dict[str, Dict[str, object]] = {}
    wanted = list(binder_chains) + list(target_chains)
    for path in structures:
        chains = mod.get_chain_sequences(str(path), wanted, prefer_entity_seq=True)
        design_id = _design_id(path)
        missing = [c for c in binder_chains if not chains.get(c)]
        if missing:
            logging.warning(
                "%s: no binder chain %s, skipping", path.name, ",".join(missing)
            )
            continue
        binders = {c: chains[c] for c in binder_chains}
        targets = {c: chains[c] for c in target_chains if chains.get(c)}
        if not targets:
            logging.warning(
                "%s: none of the target chains %s held an amino-acid sequence, skipping",
                path.name,
                ",".join(target_chains),
            )
            continue
        out[design_id] = {"binders": binders, "targets": targets}
    return out


def target_polymer_chains(
    sequences: Dict[str, Dict[str, object]],
    target_chains: List[str],
    on_unsupported: str = "error",
    entities_missing_from: List[str] = None,
    has_spec: bool = True,
) -> tuple:
    """(kept chains, dropped chains) among the requested target chains, in order.

    A chain that never yields an amino-acid sequence is a nucleic acid or a
    non-polymer entity (an N-glycan, say). A protein FASTA cannot express it, so
    refolding without it scores a complex the binder was not designed against. That
    is the failure this work exists to remove, so it is an error by default and
    proceeding without the entity has to be asked for.

    `entities_missing_from` names the selected engines that do NOT read REFOLD_SPEC's
    folding spec, which is how those chains reach the engines that do. None of them
    means every engine in this run folds the whole assembly, so the chain is absent
    from the FASTA without being absent from the prediction, and nothing is dropped.
    """
    present = [
        c for c in target_chains if any(c in v["targets"] for v in sequences.values())
    ]
    missing = [c for c in target_chains if c not in present]
    if not missing:
        return present, []

    engines = list(entities_missing_from or [])
    if has_spec and entities_missing_from is not None and not engines:
        logging.info(
            "target chain(s) %s have no amino-acid sequence, so they are not in "
            "targets.fasta. Every engine in this run folds them from the spec instead.",
            ",".join(missing),
        )
        return present, []

    where = (
        f" with {', '.join(engines)}"
        if engines
        else ("" if has_spec else " (no folding spec was generated, e.g. PDB inputs)")
    )
    if on_unsupported == "error":
        raise SystemExit(
            f"ERROR: target chain(s) {','.join(missing)} have no amino-acid sequence. A "
            "nucleic acid, glycan, ligand or ion cannot be carried in a protein FASTA, so "
            f"the refolded complex{where} would be missing it and the interface scores "
            "would describe a complex the binder was not designed against. Pass "
            "--refold_drop_unsupported_entities to refold without them anyway; the score "
            "rows are stamped with what was dropped. Re-run with -resume: the designs are "
            "already in the work directory."
        )
    logging.warning(
        "target chain(s) %s have no amino-acid sequence and are left out of the "
        "refold%s. A nucleic acid, glycan, ligand or ion cannot be carried in a protein "
        "FASTA, so the refolded complex will not contain it.",
        ",".join(missing),
        where,
    )
    return present, missing


def _subsequence_matches(designed: str, supplied: str) -> bool:
    """True when `designed` appears in `supplied`, treating X as a wildcard."""
    d = designed.upper()
    s = supplied.upper()
    if not d:
        return True
    if "X" not in d and "X" not in s:
        return d in s
    n, m = len(d), len(s)
    if n > m:
        return False
    for offset in range(m - n + 1):
        if all(
            d[i] == s[offset + i] or d[i] == "X" or s[offset + i] == "X"
            for i in range(n)
        ):
            return True
    return False


def spec_non_protein_chains(spec_path: Path) -> List[str]:
    """Return non-protein chain IDs (ligands, DNA, RNA) declared in `spec_path`."""
    if not spec_path.exists() or spec_path.stat().st_size == 0:
        return []
    data = json.loads(spec_path.read_text())
    out: List[str] = []
    for item in data.get("sequences", []) or []:
        for key in ("ligand", "dna", "rna"):
            ent = item.get(key)
            if not ent:
                continue
            ids = ent.get("id")
            ids_list = [ids] if isinstance(ids, str) else list(ids or [])
            for cid in ids_list:
                if cid not in out:
                    out.append(cid)
    return out


def openfold3_spec_unsupported_details(spec_path: Path) -> tuple:
    """Return (reasons, dropped_chain_ids) OpenFold3 cannot carry in `spec_path`."""
    if not spec_path.exists() or spec_path.stat().st_size == 0:
        return [], []
    data = json.loads(spec_path.read_text())
    ligand_ids = set()
    nuc_ids = set()
    reasons: List[str] = []
    dropped: List[str] = []
    for item in data.get("sequences", []) or []:
        lig = item.get("ligand")
        if lig:
            ids = lig.get("id")
            ids_list = [ids] if isinstance(ids, str) else list(ids or [])
            ligand_ids.update(ids_list)
            codes = lig.get("ccdCodes") or []
            if len(codes) > 1:
                reasons.append(f"multi-CCD ligand {','.join(ids_list)} ({'+'.join(codes)})")
                for cid in ids_list:
                    if cid not in dropped:
                        dropped.append(cid)
        for nk in ("dna", "rna"):
            nuc = item.get(nk)
            if nuc:
                ids = nuc.get("id")
                ids_list = [ids] if isinstance(ids, str) else list(ids or [])
                nuc_ids.update(ids_list)
    for bond in data.get("bondedAtomPairs", []) or []:
        (c1, _, _), (c2, _, _) = bond
        if c1 in ligand_ids or c2 in ligand_ids:
            reasons.append(f"covalent ligand bond {c1}--{c2}")
            for cid in (c1, c2):
                if cid in ligand_ids and cid not in dropped:
                    dropped.append(cid)
        elif c1 in nuc_ids or c2 in nuc_ids:
            reasons.append(f"nucleic-acid covalent bond {c1}--{c2}")
        else:
            reasons.append(f"polymer covalent bond {c1}--{c2}")
    return reasons, dropped


def spec_protein_only_unsupported_features(spec_path: Path) -> List[str]:
    """Return PTM / covalent-bond feature descriptions in `spec_path` unsupported by protein-only engines (AF2)."""
    if not spec_path.exists() or spec_path.stat().st_size == 0:
        return []
    data = json.loads(spec_path.read_text())
    reasons: List[str] = []
    for item in data.get("sequences", []) or []:
        prot = item.get("protein")
        if prot and prot.get("modifications"):
            ids = prot.get("id")
            ids_str = ids if isinstance(ids, str) else ",".join(ids or [])
            reasons.append(f"PTM modification(s) on chain {ids_str}")
    bonds = data.get("bondedAtomPairs") or []
    if bonds:
        reasons.append(f"{len(bonds)} covalent bond(s)")
    return reasons


def consensus_targets(
    sequences: Dict[str, Dict[str, object]],
    chains: List[str],
    allow_disagreement: bool = False,
) -> Dict[str, str]:
    """The target sequence shared by the designs, per target chain.

    Preserved contig segments are copied from the input, so every design should carry
    an identical target. A disagreement means designs were built against different
    targets, which would make the refold broadcast one target to all of them - so fail
    by default unless --target-fasta was explicitly supplied.
    """
    out: Dict[str, str] = {}
    for chain in chains:
        counts = Counter(
            v["targets"][chain] for v in sequences.values() if chain in v["targets"]
        )
        if len(counts) > 1:
            lengths = sorted({len(s) for s in counts})
            reps = []
            seen_seqs = set()
            for did in sorted(sequences):
                seq = sequences[did]["targets"].get(chain)
                if seq is not None and seq not in seen_seqs:
                    seen_seqs.add(seq)
                    reps.append(did)
            if not allow_disagreement:
                raise SystemExit(
                    f"ERROR: designs disagree on the sequence of target chain {chain} "
                    f"({len(counts)} distinct sequences, lengths {lengths}; examples: "
                    f"{', '.join(reps[:5])}). REFOLD folds every binder against a single "
                    "target assembly and shared folding spec. Split the batch by target, "
                    "or pass --refold_target_fasta to explicitly set the target sequence."
                )
            logging.warning(
                "designs disagree on the sequence of target chain %s (%d distinct, "
                "lengths %s); using the most common one for --target-fasta check",
                chain,
                len(counts),
                lengths,
            )
        out[chain] = counts.most_common(1)[0][0]
    return out


def _expand_chain_map(chain_map: Dict[str, object], chains: List[str]) -> set:
    out = set()
    for c in chains:
        val = chain_map.get(c, c)
        if isinstance(val, list):
            out.update(str(v) for v in val)
        else:
            out.add(str(val))
    return out


def _format_chemistry_signature(sig: tuple) -> str:
    if not sig or sig == ((), ()):
        return "none"
    chain_sigs, bonds = sig
    parts = []
    for cid, items in chain_sigs:
        res_str = ",".join(f"{name}@{pos}{ic}" for pos, ic, name in items)
        parts.append(f"{cid}:[{res_str}]")
    if bonds:
        parts.append(
            "bonds:["
            + ",".join(
                f"{e1[0]}:{e1[1]}{e1[2]}:{e1[3]}-{e2[0]}:{e2[1]}{e2[2]}:{e2[3]}"
                for e1, e2 in bonds
            )
            + "]"
        )
    return " ".join(parts) if parts else "none"


def check_target_chemistry_consistency(
    structures: List[Path],
    binder_chains: List[str],
    selected_ids: set,
) -> None:
    """Reject batches whose target non-polymer/modified-residue signatures differ."""
    if len(structures) <= 1:
        return
    mod = _load_pdb_to_fasta()
    by_sig: Dict[tuple, str] = {}
    for path in structures:
        did = _design_id(path)
        if did not in selected_ids:
            continue
        sig = mod.target_chemistry_signature(path, binder_chains)
        by_sig.setdefault(sig, did)
    if len(by_sig) > 1:
        details = "; ".join(
            f"{did} ({_format_chemistry_signature(sig)})"
            for sig, did in sorted(by_sig.items(), key=lambda kv: kv[1])[:5]
        )
        raise SystemExit(
            f"ERROR: designs differ in target non-protein/modified residue composition "
            f"({len(by_sig)} distinct signatures: {details}). REFOLD extracts one shared "
            "folding spec per batch and would otherwise apply one design's ligands, "
            "glycans, nucleic acids or PTMs to every design. Run refold separately per "
            "target/ligand condition."
        )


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
    parser.add_argument(
        "--binder-chain",
        required=True,
        help="Binder chain id(s) in the design, comma-separated for a multi-chain binder",
    )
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
        "--binder-fasta-dir",
        default="binder_fastas",
        help="Directory for the per-design binder FASTAs, one file per design holding "
        "its binder chains in --binder-chain order",
    )
    parser.add_argument(
        "--binder-chains-out",
        default="binder_chains.tsv",
        help="record_id -> design_id, design_chain for the binder FASTA, so the "
        "refold can group a multi-chain design's records back together",
    )
    parser.add_argument(
        "--target-chains-out",
        default="target_chains.tsv",
        help="Design chain id for each targets.fasta record, in record order",
    )
    parser.add_argument(
        "--dropped-chains-out",
        default="dropped_chains.txt",
        help="Requested target chains left out for want of a sequence, one per line. "
        "Always written, empty when nothing was dropped, so the score rows downstream "
        "can be stamped with it.",
    )
    parser.add_argument(
        "--on-unsupported",
        choices=("error", "drop"),
        default="error",
        help="What to do with a requested target chain that holds no amino-acid "
        "sequence [default: error]",
    )
    parser.add_argument(
        "--entities-missing-from",
        default=None,
        help="Comma-separated engines in this run that do NOT fold REFOLD_SPEC's "
        "folding spec, and so really would be missing a chain that has no sequence. "
        "Empty means every engine folds it and nothing is dropped; unset means the "
        "question was not asked and a missing chain is unsupported for all of them.",
    )
    parser.add_argument(
        "--spec",
        default=None,
        help="Optional REFOLD_SPEC AF3 JSON to check engine-specific spec limits (e.g. openfold3 multi-CCD ligands).",
    )
    parser.add_argument(
        "--spec-limited-engines",
        default="",
        help="Comma-separated spec-capable engines with narrower support (e.g. openfold3).",
    )
    parser.add_argument(
        "--spec-chain-map",
        default=None,
        help="Optional JSON mapping design author_asym_id -> spec label_asym_id (str or list).",
    )
    parser.add_argument(
        "--target-structure-override",
        action="store_true",
        help="Treat --target-fasta as a full replacement assembly from --refold_target_structure "
        "(skip design target chemistry consistency and allow differing chain counts).",
    )
    args = parser.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")

    binder_chains = [c for c in args.binder_chain.split(",") if c]
    if not binder_chains:
        raise SystemExit("--binder-chain is empty")
    duplicate = [c for c in binder_chains if binder_chains.count(c) > 1]
    if duplicate:
        raise SystemExit(
            f"--binder-chain {args.binder_chain}: chain {duplicate[0]} is named twice"
        )
    overlap = [c for c in binder_chains if c in args.target_chain.split(",")]
    if overlap:
        raise SystemExit(
            f"--binder-chain and --target-chain both name chain {overlap[0]}: a chain "
            "is either designed or held fixed, and folding it twice would duplicate it."
        )
    target_chains = [c for c in args.target_chain.split(",") if c]
    if not target_chains:
        raise SystemExit("--target-chain is empty")
    dup_target = [c for c in target_chains if target_chains.count(c) > 1]
    if dup_target:
        raise SystemExit(
            f"--target-chain {args.target_chain}: chain {dup_target[0]} is named twice"
        )

    mod = _load_pdb_to_fasta()
    structures = [Path(p) for p in mod.expand_structure_inputs(args.structures)]
    if not structures:
        logging.error("no structures found in %s", args.structures)
        return 1

    sequences = collect_sequences(structures, binder_chains, target_chains)
    if not sequences:
        logging.error(
            "no design had binder chain(s) %s and at least one of the target chains %s",
            ",".join(binder_chains),
            ",".join(target_chains),
        )
        return 1

    if not args.target_structure_override:
        check_target_chemistry_consistency(structures, binder_chains, set(sequences))

    entities_missing_from = (
        None
        if args.entities_missing_from is None
        else [e for e in args.entities_missing_from.split(",") if e]
    )
    spec_path = Path(args.spec) if args.spec else None
    spec_chain_map: Dict[str, object] = {}
    if args.spec_chain_map:
        cm_path = Path(args.spec_chain_map)
        if cm_path.exists() and cm_path.stat().st_size > 0:
            raw_cm = json.loads(cm_path.read_text())
            if isinstance(raw_cm, dict):
                spec_chain_map = {str(k): v for k, v in raw_cm.items()}
    mapped_target_set = _expand_chain_map(spec_chain_map, target_chains)
    mapped_binder_set = _expand_chain_map(spec_chain_map, binder_chains)
    spec_non_prot = spec_non_protein_chains(spec_path) if spec_path is not None else []
    spec_non_prot_set = set(spec_non_prot)
    present_prot = {c for v in sequences.values() for c in v["targets"]}
    # When no spec is present (e.g. PDB-only designs), inspect all chain IDs in the
    # design structures (including non-protein HETATM chains) so real non-protein PDB
    # chains still flow through --on-unsupported, while typos / truly absent chains fail.
    struct_chain_ids = set()
    if spec_path is None:
        import gzip as _gzip
        from Bio.PDB import MMCIFParser as _MMCIFParser, PDBParser as _PDBParser

        for p in structures:
            lower = p.name.lower()
            is_cif = lower.endswith(".cif") or lower.endswith(".cif.gz") or lower.endswith(".mmcif") or lower.endswith(".mmcif.gz")
            opener = _gzip.open if lower.endswith(".gz") else open
            try:
                with opener(p, "rt") as fh:
                    st = (_MMCIFParser(QUIET=True) if is_cif else _PDBParser(QUIET=True)).get_structure("s", fh)
                for ch in st[0]:
                    struct_chain_ids.add(ch.get_id())
            except Exception as exc:
                logging.warning("could not inspect chain IDs in %s: %s", p.name, exc)
    absent_requested = [
        c for c in target_chains
        if c not in present_prot
        and not (_expand_chain_map(spec_chain_map, [c]) & spec_non_prot_set)
        and (c not in struct_chain_ids or spec_path is not None)
        and not args.target_structure_override
    ]
    if absent_requested:
        raise SystemExit(
            f"ERROR: requested target chain(s) {','.join(absent_requested)} were not found "
            "in any design structure (as protein) or in the folding spec (as nucleic acid/ligand/ion). "
            "Check --refold_target_chain for typos or missing chains."
        )

    spec_extra_chains = [
        c for c in spec_non_prot if c not in mapped_binder_set and c not in mapped_target_set
    ]

    has_spec = spec_path is not None and spec_path.exists() and spec_path.stat().st_size > 0
    polymer_chains, dropped_chains = target_polymer_chains(
        sequences,
        target_chains,
        args.on_unsupported,
        entities_missing_from,
        has_spec=has_spec,
    )

    # Gate non-protein spec label IDs separately from design author target_chains
    # so label IDs can never collide with or duplicate author chain IDs in targets.fasta.
    if spec_extra_chains and entities_missing_from:
        where = f" with {', '.join(entities_missing_from)}"
        if args.on_unsupported == "error":
            raise SystemExit(
                f"ERROR: refold spec contains non-protein chain(s) {','.join(spec_extra_chains)} "
                f"that cannot be represented{where}. Pass --refold_drop_unsupported_entities "
                "to fold without them anyway."
            )
        logging.warning(
            "refold spec non-protein chain(s) %s dropped%s",
            ",".join(spec_extra_chains),
            where,
        )
        for cid in spec_extra_chains:
            if cid not in dropped_chains:
                dropped_chains.append(cid)

    if entities_missing_from and spec_path is not None:
        prot_only_reasons = spec_protein_only_unsupported_features(spec_path)
        if prot_only_reasons:
            where = f" with {', '.join(entities_missing_from)}"
            if args.on_unsupported == "error":
                raise SystemExit(
                    f"ERROR: refold spec contains feature(s) that cannot be carried{where}: "
                    f"{'; '.join(prot_only_reasons)}. Pass --refold_drop_unsupported_entities "
                    "to fold without them anyway."
                )
            logging.warning(
                "refold spec contains feature(s) dropped%s: %s",
                where,
                "; ".join(prot_only_reasons),
            )
            for reason in prot_only_reasons:
                tag = "PTMs" if reason.startswith("PTM") else "bonds"
                if tag not in dropped_chains:
                    dropped_chains.append(tag)

    spec_limited = [e for e in args.spec_limited_engines.split(",") if e]
    if "openfold3" in spec_limited and spec_path is not None:
        of3_reasons, of3_dropped = openfold3_spec_unsupported_details(spec_path)
        if of3_reasons:
            if args.on_unsupported == "error":
                raise SystemExit(
                    f"ERROR: openfold3 cannot represent refold spec feature(s): "
                    f"{'; '.join(of3_reasons)}. Pass --refold_drop_unsupported_entities "
                    "to drop those entities on openfold3 and fold the rest."
                )
            logging.warning(
                "openfold3 cannot carry refold spec feature(s): %s (dropping %s on openfold3)",
                "; ".join(of3_reasons),
                ",".join(of3_dropped) if of3_dropped else "unsupported bonds",
            )
            for cid in of3_dropped:
                if cid not in dropped_chains:
                    dropped_chains.append(cid)

    if args.target_structure_override:
        if not args.target_fasta:
            raise SystemExit("ERROR: --target-structure-override requires --target-fasta")
        records = []
        rid = None
        chunks: List[str] = []
        with open(Path(args.target_fasta)) as handle:
            for line in handle:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if rid is not None and chunks:
                        records.append((rid, "".join(chunks).upper()))
                    rid = line[1:].split()[0] if len(line) > 1 else ""
                    chunks = []
                else:
                    chunks.append(line)
            if rid is not None and chunks:
                records.append((rid, "".join(chunks).upper()))
        if not records:
            raise SystemExit(f"--target-fasta {args.target_fasta}: no sequence records")
        target_seqs = [seq for _, seq in records]
        names = (
            [args.target_id]
            if len(records) == 1
            else [f"{args.target_id}_{rec_id}" for rec_id, _ in records]
        )
        tc_names = (
            [args.target_id]
            if len(polymer_chains) == 1
            else [f"{args.target_id}_{c}" for c in polymer_chains]
        )
    else:
        design_targets = consensus_targets(
            sequences, polymer_chains, allow_disagreement=bool(args.target_fasta)
        )

        if args.target_fasta:
            target_seqs = read_target_fasta(Path(args.target_fasta), len(polymer_chains))
            for chain, supplied in zip(polymer_chains, target_seqs):
                designed = design_targets[chain]
                if not _subsequence_matches(designed, supplied):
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
        tc_names = names
    write_fasta(Path(args.targets_out), list(zip(names, target_seqs)))
    # One record per binder chain per design, designs in id order and chains in
    # --binder-chain order: the pair FASTA is written target chains first then these,
    # and every engine assigns chain letters positionally from that order. A
    # single-chain binder keeps the bare design id as its record name, so the
    # two-chain refold that every existing run does writes the same FASTA as before.
    binder_records = []
    binder_rows = []
    for design_id in sorted(sequences):
        for chain in binder_chains:
            name = design_id if len(binder_chains) == 1 else f"{design_id}_{chain}"
            binder_records.append((name, sequences[design_id]["binders"][chain]))
            binder_rows.append((name, design_id, chain))
    write_fasta(Path(args.binders_out), binder_records)
    # One FASTA per design as well as the combined one: a multi-chain binder is an
    # assembly, and the refold folds it as such. Written here rather than split out of
    # the combined file downstream because this is where the chain order is known -
    # record order in a FASTA is the only thing that decides chain lettering, and
    # recovering it from record names would mean parsing ids back apart.
    per_design = Path(args.binder_fasta_dir)
    per_design.mkdir(parents=True, exist_ok=True)
    for design_id in sorted(sequences):
        write_fasta(
            per_design / f"{design_id}.fasta",
            [
                (
                    design_id if len(binder_chains) == 1 else f"{design_id}_{chain}",
                    sequences[design_id]["binders"][chain],
                )
                for chain in binder_chains
            ],
        )
    with open(args.binder_chains_out, "w") as handle:
        handle.write("record_id\tdesign_id\tdesign_chain\n")
        for name, design_id, chain in binder_rows:
            handle.write(f"{name}\t{design_id}\t{chain}\n")
    with open(args.dropped_chains_out, "w") as handle:
        for chain in dropped_chains:
            handle.write(f"{chain}\n")
    with open(args.target_chains_out, "w") as handle:
        handle.write("record_id\tdesign_chain\n")
        for name, chain in zip(tc_names, polymer_chains):
            handle.write(f"{name}\t{chain}\n")
    logging.info(
        "wrote %d designs x %d binder chain(s) (%s) against 1 target of %d chain(s): %s",
        len(sequences),
        len(binder_chains),
        ",".join(binder_chains),
        len(polymer_chains),
        ",".join(polymer_chains),
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
