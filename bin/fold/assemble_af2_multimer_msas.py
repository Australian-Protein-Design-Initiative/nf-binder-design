#!/usr/bin/env python3
# /// script
# requires-python = ">=3.8"
# ///
"""
Assemble an AF2 multimer precomputed-MSA tree for a target+binder pulldown complex.

The pair FASTA holds N target records in chain order followed by exactly one
binder record. Chain directories are assigned positionally from that order.

Layout written (matches AlphaFold2 multimer --use_precomputed_msas):

  <pair_id>/
    msas/
      A/   # target 1: from jackhmmer dir, ColabFold/mmseqs2 a3m, or query-only
      ...  # further target chains, same three-way precedence
      Z/   # binder: always query-only (pulldown binders have no useful homologs)

Required per-chain files (created as query-only when absent):
  uniref90_hits.sto, mgnify_hits.sto, bfd_uniref_hits.a3m (or bfd_uniclust_hits.a3m),
  uniprot_hits.sto, pdb_hits.hhr

features.pkl is written afterwards by af2_multimer_features_from_msas.py
(the custom AF2 predict stage loads that pickle and does not rebuild it).
"""

from __future__ import annotations

import argparse
import logging
import shutil
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
log = logging.getLogger(__name__)

STO_NAMES = ("uniref90_hits.sto", "mgnify_hits.sto", "uniprot_hits.sto")
A3M_CANDIDATES = ("bfd_uniref_hits.a3m", "bfd_uniclust_hits.a3m")
HHR_NAME = "pdb_hits.hhr"


def parse_fasta(path: Path) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    header: Optional[str] = None
    parts: List[str] = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(parts)))
            header = line[1:].strip()
            parts = []
        else:
            parts.append(line)
    if header is not None:
        records.append((header, "".join(parts)))
    return records


def parse_a3m(path: Path) -> List[Tuple[str, str]]:
    """Return (header, sequence) pairs; sequences keep a3m match columns."""
    return parse_fasta(path)  # same >header / seq format


def write_query_sto(path: Path, seq_id: str, sequence: str) -> None:
    path.write_text(
        "# STOCKHOLM 1.0\n"
        f"{seq_id} {sequence}\n"
        "//\n"
    )


def write_query_a3m(path: Path, seq_id: str, sequence: str) -> None:
    path.write_text(f">{seq_id}\n{sequence}\n")


def write_empty_hhr(path: Path, seq_id: str, sequence: str) -> None:
    path.write_text(
        f"Query         {seq_id}\n"
        f"Match_columns {len(sequence)}\n"
        "No_of_seqs    1 out of 1\n"
        "Neff          1.0\n"
        "Searched_HMMs 0\n"
        "Date          \n"
        "Command       \n\n"
        " No Hit                             Prob E-value P-value  Score    SS Cols Query HMM  Template HMM\n"
    )


def a3m_to_stockholm(records: List[Tuple[str, str]]) -> str:
    """Convert a3m records to Stockholm (match columns only: upper-case + '-')."""
    lines = ["# STOCKHOLM 1.0"]
    seen: Dict[str, int] = {}
    for i, (hdr, seq) in enumerate(records):
        base = hdr.split()[0] if hdr else f"seq{i}"
        n = seen.get(base, 0)
        seen[base] = n + 1
        # AF2 parse_stockholm concatenates rows that share a name, so duplicate
        # ColabFold/UniRef hit IDs must be uniquified or the query row is merged
        # with a later hit and keep_columns overruns every other sequence.
        seq_id = base if n == 0 else f"{base}_{n + 1}"
        # Drop a3m insertions (lower-case) for Stockholm match columns
        match = "".join(c for c in seq if c.isupper() or c == "-")
        lines.append(f"{seq_id} {match}")
    lines.append("//")
    return "\n".join(lines) + "\n"


def is_dummy_path(path: Optional[Path]) -> bool:
    if path is None or not path.exists():
        return True
    name = path.name
    return name in ("empty", "empty_target_msa", "dummy") or (
        path.is_file() and path.stat().st_size == 0
    )


def find_chain_dir(msa_root: Path) -> Optional[Path]:
    """Locate a usable target MSA directory (msas/A or flat msas/)."""
    if not msa_root.exists():
        return None
    for candidate in (msa_root / "msas" / "A", msa_root / "A"):
        if candidate.is_dir() and any(candidate.iterdir()):
            return candidate
    flat = msa_root / "msas"
    if flat.is_dir() and any(flat.iterdir()):
        files = [p for p in flat.iterdir() if p.is_file()]
        if files:
            return flat
    return None


def write_chain_from_a3m(
    a3m_path: Path,
    dest_dir: Path,
    seq_id: str,
    sequence: str,
    chain: str = "A",
) -> None:
    """Materialise AF2 per-chain MSA files from a ColabFold/mmseqs2 a3m."""
    dest_dir.mkdir(parents=True, exist_ok=True)
    raw_text = a3m_path.read_text().replace("\x00", "")
    clean_lines = [ln for ln in raw_text.splitlines() if not ln.startswith("#")]
    clean_text = "\n".join(clean_lines) + ("\n" if clean_lines else "")

    records: List[Tuple[str, str]] = []
    hdr: Optional[str] = None
    seq_chunks: List[str] = []
    for line in clean_lines:
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if hdr is not None:
                records.append((hdr, "".join(seq_chunks)))
            hdr = s[1:].strip()
            seq_chunks = []
        elif hdr is not None:
            seq_chunks.append(s)
    if hdr is not None:
        records.append((hdr, "".join(seq_chunks)))

    if not records:
        log.warning("empty a3m %s; falling back to query-only for chain %s", a3m_path, chain)
        copy_or_query(None, dest_dir, seq_id, sequence, force_query_only=True)
        return

    first_seq = "".join(c for c in records[0][1] if c.isupper() or c == "-").replace("-", "")
    if first_seq.upper() != sequence.upper():
        raise ValueError(
            f"chain {chain}: first sequence in {a3m_path.name} does not match the FASTA "
            f"record - MSA files are not in chain order"
        )

    # Full MSA as the hhblits-style a3m source AF2 always merges (stripped of ColabFold '#' / NUL).
    (dest_dir / A3M_CANDIDATES[0]).write_text(clean_text)
    # Same alignment as Stockholm for uniref90 (depth preserved once in merge).
    (dest_dir / "uniref90_hits.sto").write_text(a3m_to_stockholm(records))
    # Query-only for the other sources so we do not triple-count the same hits.
    write_query_sto(dest_dir / "mgnify_hits.sto", seq_id, sequence)
    write_query_sto(dest_dir / "uniprot_hits.sto", seq_id, sequence)
    write_empty_hhr(dest_dir / HHR_NAME, seq_id, sequence)
    log.info(
        "chain %s from a3m %s (%d sequences) -> %s",
        chain,
        a3m_path.name,
        len(records),
        dest_dir,
    )


def copy_or_query(
    src_dir: Optional[Path],
    dest_dir: Path,
    seq_id: str,
    sequence: str,
    *,
    force_query_only: bool,
) -> None:
    dest_dir.mkdir(parents=True, exist_ok=True)

    for name in STO_NAMES:
        dest = dest_dir / name
        src = src_dir / name if src_dir and not force_query_only else None
        if src is not None and src.is_file():
            shutil.copy2(src, dest)
        else:
            write_query_sto(dest, seq_id, sequence)

    a3m_copied = False
    if src_dir and not force_query_only:
        for name in A3M_CANDIDATES:
            src = src_dir / name
            if src.is_file():
                shutil.copy2(src, dest_dir / name)
                a3m_copied = True
                break
    if not a3m_copied:
        write_query_a3m(dest_dir / A3M_CANDIDATES[0], seq_id, sequence)

    hhr_dest = dest_dir / HHR_NAME
    hhr_src = src_dir / HHR_NAME if src_dir and not force_query_only else None
    if hhr_src is not None and hhr_src.is_file():
        shutil.copy2(hhr_src, hhr_dest)
    else:
        write_empty_hhr(hhr_dest, seq_id, sequence)


def resolve_target_msas(
    paths: Optional[List[Path]],
    n_targets: int,
    flag: str,
) -> Optional[List[Path]]:
    """Per-target-chain MSA inputs, or None when the slot is unused.

    Nextflow cannot stage the same dummy stub N times (filename collision), so a
    single dummy entry means "no MSAs for any chain". Anything else must line up
    one-to-one with the target chains, or a chain would be given another chain's
    alignment.
    """
    if not paths:
        return None
    if len(paths) == 1 and is_dummy_path(paths[0]):
        return None
    if len(paths) != n_targets:
        raise ValueError(f"{flag} has {len(paths)} entries but there are {n_targets} target chains")
    return paths


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--pair-fasta",
        required=True,
        type=Path,
        help="FASTA with N target records in chain order, then the binder record",
    )
    p.add_argument("--pair-id", required=True, help="Output directory name (= meta.id)")
    p.add_argument(
        "--target-msa-dirs",
        nargs="+",
        type=Path,
        default=None,
        help="Prior AF2 MSA dirs (jackhmmer layout), one per target chain, in chain order",
    )
    p.add_argument("--target-msa-dir", dest="target_msa_dirs", nargs=1, type=Path, help=argparse.SUPPRESS)
    p.add_argument(
        "--target-a3ms",
        nargs="+",
        type=Path,
        default=None,
        help="ColabFold/mmseqs2 a3ms, one per target chain, in chain order (used when no jackhmmer MSA dir)",
    )
    p.add_argument("--target-a3m", dest="target_a3ms", nargs=1, type=Path, help=argparse.SUPPRESS)
    p.add_argument(
        "--n-targets",
        type=int,
        default=None,
        help="Number of target chains at the start of --pair-fasta (default: len(records) - 1; "
        "required when the binder has more than one chain)",
    )
    p.add_argument("-o", "--output-dir", type=Path, required=True, help="Parent dir; writes <pair-id>/ under it")
    args = p.parse_args()

    records = parse_fasta(args.pair_fasta)
    if len(records) < 2:
        log.error("pair FASTA needs >= 2 records, got %d", len(records))
        return 1
    if len(records) > 26:
        log.error("pair FASTA has %d records; AF2 chain letters run out past 26", len(records))
        return 1
    n_targets = args.n_targets if args.n_targets is not None else len(records) - 1
    if not (1 <= n_targets < len(records)):
        log.error("--n-targets %d out of range for %d-record pair FASTA", n_targets, len(records))
        return 1

    try:
        msa_dirs = resolve_target_msas(args.target_msa_dirs, n_targets, "--target-msa-dirs")
        a3ms = resolve_target_msas(args.target_a3ms, n_targets, "--target-a3ms")
    except ValueError as exc:
        log.error("%s", exc)
        return 1

    out_root = args.output_dir / args.pair_id
    if out_root.exists():
        shutil.rmtree(out_root)
    msas = out_root / "msas"

    summary: List[str] = []
    for i in range(n_targets):
        chain = chr(ord("A") + i)
        hdr, seq = records[i]
        seq_id = hdr.split()[0] if hdr else chain
        dest = msas / chain

        src = None
        msa_dir = msa_dirs[i] if msa_dirs else None
        if msa_dir is not None and not is_dummy_path(msa_dir):
            src = find_chain_dir(msa_dir)
            if src is None:
                log.warning("no usable MSA files under %s", msa_dir)

        a3m = a3ms[i] if a3ms else None
        if a3m is not None and is_dummy_path(a3m):
            a3m = None
        if a3m is not None and not a3m.is_file():
            log.warning("target a3m not a file: %s", a3m)
            a3m = None

        if src is not None:
            copy_or_query(src, dest, seq_id, seq, force_query_only=False)
            summary.append(f"{chain} from {src}")
        elif a3m is not None:
            write_chain_from_a3m(a3m, dest, seq_id, seq, chain)
            summary.append(f"{chain} from a3m:{a3m.name}")
        else:
            copy_or_query(None, dest, seq_id, seq, force_query_only=True)
            summary.append(f"{chain} query-only")

        # AF2 multimer reads uniprot_hits.sto per chain for species pairing.
        uniprot = dest / "uniprot_hits.sto"
        if not uniprot.is_file():
            write_query_sto(uniprot, seq_id, seq)

    for j in range(n_targets, len(records)):
        binder_chain = chr(ord("A") + j)
        hdr_b, seq_b = records[j]
        id_b = hdr_b.split()[0] if hdr_b else binder_chain
        copy_or_query(None, msas / binder_chain, id_b, seq_b, force_query_only=True)
        summary.append(f"{binder_chain} query-only (binder)")

    log.info("assembled %s (%s)", out_root, ", ".join(summary))
    return 0


if __name__ == "__main__":
    sys.exit(main())
