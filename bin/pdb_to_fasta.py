#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = [
#     "biopython",
# ]
# ///

import sys
import os
import re
import argparse
import logging
import csv
import gzip
from pathlib import Path
from typing import Collection, List, Optional, Dict, Any, Tuple
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Polypeptide import protein_letters_3to1, protein_letters_3to1_extended, is_aa

_SKIP_NAMES = frozenset({"empty.cif", "empty"})
_STRUCTURE_GLOBS = ("*.pdb", "*.cif", "*.mmcif", "*.pdb.gz", "*.cif.gz", "*.mmcif.gz")
STANDARD_AA_3 = frozenset(protein_letters_3to1)
_WATER_RESNAMES = frozenset({"HOH", "WAT", "DOD"})

# is_aa() says no to UNK, so without this an unknown residue would vanish from the
# sequence instead of taking a position in it, shifting every residue after it.
_UNKNOWN_AA = frozenset({"UNK"})

# Chain extraction runs once per design, so the same substitution would otherwise be
# reported once per file.
_reported_substitutions = set()


def _as_cif_list(val: Any) -> List[str]:
    if val is None:
        return []
    if isinstance(val, list):
        return [str(v) for v in val]
    return [str(val)]


def _warn_substituted_residues(chain_id: str, substituted: set) -> None:
    if substituted and frozenset(substituted) not in _reported_substitutions:
        _reported_substitutions.add(frozenset(substituted))
        logging.warning(
            "chain %s: %s read as the parent residue; the modification itself is "
            "not carried in the sequence",
            chain_id,
            ", ".join(
                f"{n}->{protein_letters_3to1_extended.get(n, 'X')}"
                for n in sorted(substituted)
            ),
        )


def _get_cif_entity_protein_sequences(
    cif_file: str, chain_ids: Optional[List[str]] = None
) -> Dict[str, str]:
    """Read full polypeptide sequences per auth chain from mmCIF `_entity_poly_seq`.

    Returns `{}` if `_entity_poly` or `_entity_poly_seq` is absent so callers can
    fall back to coordinate (`_atom_site`) extraction.
    """
    opener = gzip.open if cif_file.lower().endswith(".gz") else open
    with opener(cif_file, "rt") as fh:
        data = MMCIF2Dict(fh)

    ent_ids = _as_cif_list(data.get("_entity_poly.entity_id"))
    ent_types = _as_cif_list(data.get("_entity_poly.type"))
    ent_strands = _as_cif_list(data.get("_entity_poly.pdbx_strand_id"))
    seq_ent_ids = _as_cif_list(data.get("_entity_poly_seq.entity_id"))
    seq_nums = _as_cif_list(data.get("_entity_poly_seq.num"))
    seq_mons = _as_cif_list(data.get("_entity_poly_seq.mon_id"))
    if not (ent_ids and ent_types and seq_ent_ids and seq_nums and seq_mons):
        return {}

    per_entity: Dict[str, tuple[str, set]] = {}
    seen_pos: set = set()
    seqs_buf: Dict[str, List[str]] = {}
    subs_buf: Dict[str, set] = {}
    for eid, num, mon in zip(seq_ent_ids, seq_nums, seq_mons):
        key = (eid, num)
        if key in seen_pos:
            continue
        seen_pos.add(key)
        res_name = mon.strip().upper()
        one_letter = "X" if res_name in _UNKNOWN_AA else protein_letters_3to1_extended.get(res_name, "X")
        seqs_buf.setdefault(eid, []).append(one_letter)
        if res_name not in protein_letters_3to1:
            subs_buf.setdefault(eid, set()).add(res_name)
    for eid, chars in seqs_buf.items():
        per_entity[eid] = ("".join(chars), subs_buf.get(eid, set()))

    entity_to_auth_chains: Dict[str, List[str]] = {}
    atom_ent_ids = _as_cif_list(data.get("_atom_site.label_entity_id"))
    atom_auth_ids = _as_cif_list(data.get("_atom_site.auth_asym_id"))
    if not atom_auth_ids:
        atom_auth_ids = _as_cif_list(data.get("_atom_site.label_asym_id"))
    if atom_ent_ids and len(atom_ent_ids) == len(atom_auth_ids):
        for aeid, acid in zip(atom_ent_ids, atom_auth_ids):
            c = acid.strip()
            if not c or c in ("?", "."):
                continue
            bucket = entity_to_auth_chains.setdefault(aeid, [])
            if c not in bucket:
                bucket.append(c)

    sequences: Dict[str, str] = {}
    wanted = set(chain_ids) if chain_ids else None
    for idx, (eid, etype) in enumerate(zip(ent_ids, ent_types)):
        if not etype.lower().startswith("polypeptide"):
            continue
        seq_info = per_entity.get(eid)
        if not seq_info:
            continue
        seq, substituted = seq_info
        raw_strands = ent_strands[idx] if idx < len(ent_strands) else ""
        tokens = [s.strip() for s in raw_strands.split(",") if s.strip()]
        has_placeholder = not tokens or any(t in ("?", ".") for t in tokens)
        explicit = [t for t in tokens if t not in ("?", ".")]
        if has_placeholder:
            recovered = entity_to_auth_chains.get(eid, [])
            strands = list(explicit)
            for cid in recovered:
                if cid not in strands:
                    strands.append(cid)
        else:
            strands = explicit
        if not strands:
            logging.warning(
                "%s: _entity_poly.pdbx_strand_id missing/placeholder (%r) for entity %s and "
                "could not be recovered from _atom_site; falling back to coordinate extraction",
                cif_file,
                raw_strands,
                eid,
            )
            return {}
        for cid in strands:
            if wanted is not None and cid not in wanted:
                continue
            _warn_substituted_residues(cid, substituted)
            sequences[cid] = seq
    return sequences


def _is_aa_subsequence(obs: str, full: str) -> bool:
    """True when observed sequence appears in order inside full entity sequence (`X` wildcard)."""
    it = iter(full.upper())
    return all(any(fc == oc or "X" in (oc, fc) for fc in it) for oc in obs.upper())


def get_chain_sequences(
    pdb_file: str,
    chain_ids: Optional[List[str]] = None,
    prefer_entity_seq: bool = False,
) -> Dict[str, str]:
    """Extract one-letter amino acid sequences for specified chains in a PDB or 
    CIF file.
    
    Args:
        pdb_file: Path to the PDB/CIF file (can be gzipped)
        chain_ids: List of chain IDs to extract sequences from. If None, extract 
            all chains.
        prefer_entity_seq: For mmCIF files, read full `_entity_poly_seq` when
            present instead of observed `_atom_site` coordinates.
        
    Returns:
        Dictionary mapping chain IDs to their amino acid sequences
    """
    lower = pdb_file.lower()
    is_gzip = lower.endswith('.gz')
    is_cif = (lower[:-3] if is_gzip else lower).endswith(('.cif', '.mmcif'))

    entity_seqs: Dict[str, str] = {}
    if prefer_entity_seq and is_cif:
        entity_seqs = _get_cif_entity_protein_sequences(pdb_file, chain_ids)

    if is_cif:
        parser = MMCIFParser(QUIET=True)
    else:
        parser = PDBParser(QUIET=True)

    if is_gzip:
        with gzip.open(pdb_file, 'rt') as f:
            structure = parser.get_structure("structure", f)
    else:
        structure = parser.get_structure("structure", pdb_file)
    
    sequences = {}
    
    # Process each chain in the first model only (multi-model NMR/ensemble structures
    # would otherwise overwrite chains with later models).
    first_model = next(iter(structure), None)
    if first_model is None:
        return entity_seqs or sequences
    all_model_chains = set()
    for chain in first_model.get_chains():
        chain_id = chain.id.strip()
        if not chain_id:
            continue
        all_model_chains.add(chain_id)
            
        # Skip if specific chains requested and this one isn't in the list
        if chain_ids and chain_id not in chain_ids:
            continue
            
        # Extract amino acid sequence
        sequence = ""
        substituted = set()
        for residue in chain:
            res_name = residue.get_resname().upper()
            if not is_aa(residue) and res_name not in _UNKNOWN_AA:
                continue
            # Exclude free amino-acid HETATM ligands (standard 20 AAs carrying HETATM
            # records such as free glycine/glutamate cofactors sharing a protein chain ID)
            # while keeping modified polymer residues (MSE, SEP, TPO, PTR, etc.).
            if residue.id[0] != " " and res_name in protein_letters_3to1:
                continue
            # is_aa() gates on protein_letters_3to1_extended (1032 entries), so
            # looking the residue up in protein_letters_3to1 (20 entries) turned
            # every modified residue into X. bin/fold/match_templates.py maps them
            # correctly via gemmi, which left the same chain with two different
            # sequences depending on which script read it.
            one_letter = protein_letters_3to1_extended.get(res_name, "X")
            if res_name not in protein_letters_3to1:
                substituted.add(res_name)
            sequence += one_letter

        _warn_substituted_residues(chain_id, substituted)

        if sequence:
            sequences[chain_id] = sequence

    if entity_seqs:
        reconciled: Dict[str, str] = {}
        for cid, eseq in entity_seqs.items():
            cseq = sequences.get(cid)
            if cseq is not None:
                if _is_aa_subsequence(cseq, eseq):
                    reconciled[cid] = eseq
                else:
                    logging.warning(
                        "%s: chain %s observed coordinates (%d aa) do not match _entity_poly_seq "
                        "(%d aa); using coordinate sequence",
                        pdb_file, cid, len(cseq), len(eseq),
                    )
                    reconciled[cid] = cseq
            elif cid not in all_model_chains:
                reconciled[cid] = eseq
        for cid, cseq in sequences.items():
            if cid not in reconciled:
                reconciled[cid] = cseq
        return reconciled

    return sequences


def _extract_cif_covalent_bonds(
    path: Path, is_gzip: bool, excluded: set
) -> Tuple[Tuple[Tuple[str, str, str, str], Tuple[str, str, str, str]], ...]:
    """Canonicalised covalent `_struct_conn` pairs among non-excluded chains."""
    opener = gzip.open if is_gzip else open
    with opener(path, "rt") as handle:
        data = MMCIF2Dict(handle)

    conn_types = _as_cif_list(data.get("_struct_conn.conn_type_id"))
    if not conn_types:
        return ()

    def _col(tag: str) -> List[str]:
        return _as_cif_list(data.get(tag))

    a1 = _col("_struct_conn.ptnr1_auth_asym_id") or _col("_struct_conn.ptnr1_label_asym_id")
    a2 = _col("_struct_conn.ptnr2_auth_asym_id") or _col("_struct_conn.ptnr2_label_asym_id")
    s1 = _col("_struct_conn.ptnr1_auth_seq_id") or _col("_struct_conn.ptnr1_label_seq_id")
    s2 = _col("_struct_conn.ptnr2_auth_seq_id") or _col("_struct_conn.ptnr2_label_seq_id")
    c1 = _col("_struct_conn.ptnr1_auth_comp_id") or _col("_struct_conn.ptnr1_label_comp_id")
    c2 = _col("_struct_conn.ptnr2_auth_comp_id") or _col("_struct_conn.ptnr2_label_comp_id")
    at1 = _col("_struct_conn.ptnr1_label_atom_id")
    at2 = _col("_struct_conn.ptnr2_label_atom_id")

    n = min(len(conn_types), len(a1), len(a2), len(s1), len(s2), len(c1), len(c2), len(at1), len(at2))
    bonds = set()
    for i in range(n):
        if conn_types[i].strip().lower() != "covale":
            continue
        ch1, ch2 = a1[i].strip(), a2[i].strip()
        if ch1 in excluded or ch2 in excluded:
            continue
        e1 = (ch1, s1[i].strip(), c1[i].strip().upper(), at1[i].strip().upper())
        e2 = (ch2, s2[i].strip(), c2[i].strip().upper(), at2[i].strip().upper())
        bonds.add((e1, e2) if e1 <= e2 else (e2, e1))
    return tuple(sorted(bonds))


def target_chemistry_signature(
    path: Path, exclude_chains: Collection[str] = ()
) -> Tuple[
    Tuple[Tuple[str, Tuple[Tuple[int, str, str], ...]], ...],
    Tuple[Tuple[Tuple[str, str, str, str], Tuple[str, str, str, str]], ...],
]:
    """Ordered non-water/non-canonical-AA residues and covalent bonds per non-excluded chain.

    Captures nucleic-acid sequence order (AT vs TA), exact modification positions,
    component copies, and mmCIF `_struct_conn` covalent bond endpoints so batch
    refold/pulldown can detect mixed target chemistry before sharing a folding spec.
    """
    p = Path(path)
    lower = p.name.lower()
    is_gzip = lower.endswith(".gz")
    is_cif = (lower[:-3] if is_gzip else lower).endswith((".cif", ".mmcif"))
    parser = MMCIFParser(QUIET=True) if is_cif else PDBParser(QUIET=True)
    opener = gzip.open if is_gzip else open
    with opener(p, "rt") as handle:
        structure = parser.get_structure("structure", handle)

    first_model = next(iter(structure), None)
    if first_model is None:
        return ((), ())

    excluded = {c.strip() for c in exclude_chains}
    chain_sigs: List[Tuple[str, Tuple[Tuple[int, str, str], ...]]] = []
    for chain in first_model.get_chains():
        cid = chain.id.strip()
        if not cid or cid in excluded:
            continue
        ordered: List[Tuple[int, str, str]] = []
        for res in chain:
            resname = res.get_resname().strip().upper()
            if res.id[0] == "W" or resname in _WATER_RESNAMES:
                continue
            if res.id[0] == " " and resname in STANDARD_AA_3:
                continue
            ordered.append((int(res.id[1]), str(res.id[2]).strip(), resname))
        if ordered:
            chain_sigs.append((cid, tuple(ordered)))

    bonds = _extract_cif_covalent_bonds(p, is_gzip, excluded) if is_cif else ()
    return (tuple(sorted(chain_sigs)), bonds)


def expand_structure_inputs(files: List[str]) -> List[str]:
    """Expand directory arguments to structure files; skip dummy placeholders."""
    paths: List[str] = []
    for item in files:
        p = Path(item)
        if p.is_dir():
            for pattern in _STRUCTURE_GLOBS:
                paths.extend(str(f) for f in sorted(p.glob(pattern)))
        else:
            paths.append(str(p))
    return [path for path in paths if Path(path).name not in _SKIP_NAMES]


def write_sequences_tsv(
    structure_files: List[str],
    chain_id: str,
    output_file: Optional[str] = None,
) -> int:
    """Write filename/sequence/length/chain TSV rows for one chain per structure file."""
    rows: List[tuple[str, str, int, str]] = []
    for path in structure_files:
        try:
            sequences = get_chain_sequences(path, [chain_id])
        except OSError as e:
            logging.warning("Cannot read %s: %s", path, e)
            continue
        except Exception as e:
            logging.warning("Failed to parse %s: %s", path, e)
            continue

        seq = sequences.get(chain_id)
        if not seq:
            available = ", ".join(sorted(sequences))
            logging.warning(
                "Chain %s not found in %s (available: %s)",
                chain_id,
                os.path.basename(path),
                available or "none",
            )
            continue
        rows.append((os.path.basename(path), seq, len(seq), chain_id))

    out = sys.stdout if not output_file or output_file == "-" else open(output_file, "w")
    try:
        out.write("filename\tsequence\tlength\tchain\n")
        for filename, seq, length, chain in rows:
            out.write(f"{filename}\t{seq}\t{length}\t{chain}\n")
    finally:
        if out is not sys.stdout:
            out.close()

    return len(rows)


def load_scores_table(scores_file: str) -> Dict[str, Dict[str, Any]]:
    """Load scores from a TSV file.
    
    Args:
        scores_file: Path to the TSV file containing scores
        
    Returns:
        Dictionary mapping filenames to dictionaries of scores
    """
    scores_data = {}
    
    try:
        with open(scores_file, 'r') as f:
            reader = csv.DictReader(f, delimiter='\t')
            
            # Check if 'filename' column exists
            if reader.fieldnames is None or 'filename' not in reader.fieldnames:
                logging.error(f"Error: 'filename' column not found in {scores_file}")
                return {}
                
            for row in reader:
                filename = row['filename']
                # Extract just the basename without extension to match PDB files
                basename = os.path.basename(filename)
                basename_no_ext = re.sub(r"\.(cif|mmcif|pdb)(\.gz)?$", "", basename, flags=re.IGNORECASE)
                if basename_no_ext == basename:
                    basename_no_ext = os.path.splitext(basename)[0]
                scores_data[basename_no_ext] = row
                
    except Exception as e:
        logging.error(f"Error reading scores file {scores_file}: {e}")
        return {}
        
    return scores_data


def format_score_string(scores_data: Dict[str, Any], score_columns: List[str]) -> str:
    """Format scores as a string for inclusion in FASTA headers.
    
    Args:
        scores_data: Dictionary of scores for a specific file
        score_columns: List of column names to include
        
    Returns:
        Formatted string of scores
    """
    score_parts = []
    
    for col in score_columns:
        if col in scores_data and scores_data[col]:
            score_parts.append(f"{col}={scores_data[col]}")
            
    if score_parts:
        return " " + "|".join(score_parts)
    else:
        return ""


def write_fasta(pdb_files: List[str], chain_ids: Optional[List[str]] = None,
                output_file: Optional[str] = None, scores_file: Optional[str] = None,
                score_columns: Optional[List[str]] = None, per_chain: bool = False,
                prefer_entity_seq: bool = False):
    """Extract sequences from PDB files and write them in FASTA format.
    
    Args:
        pdb_files: List of PDB files to process
        chain_ids: List of chain IDs to extract sequences from. If None, extract 
            all chains.
        output_file: Path to output file. If None or "-", write to stdout.
        scores_file: Path to TSV file containing scores
        score_columns: List of column names to include in the FASTA headers
    """
    output_lines = []
    seen_chains = set()

    # Load scores if a scores file is provided
    scores_data = {}
    if scores_file:
        scores_data = load_scores_table(scores_file)
        logging.info(f"Loaded scores for {len(scores_data)} structures")
    
    for pdb_file in pdb_files:
        logging.info(f"Processing {pdb_file}")
        
        # Get the basename without extension for the sequence ID
        basename = os.path.basename(pdb_file)
        seq_id_base = re.sub(r"\.(cif|mmcif|pdb)(\.gz)?$", "", basename, flags=re.IGNORECASE)
        if seq_id_base == basename:
            seq_id_base = os.path.splitext(basename)[0]
        
        # Get scores string if available
        score_string = ""
        if scores_file and seq_id_base in scores_data and score_columns:
            score_string = format_score_string(scores_data[seq_id_base], score_columns)
        
        # Get sequences for the chains
        sequences = get_chain_sequences(pdb_file, chain_ids, prefer_entity_seq=prefer_entity_seq)
        
        if not sequences:
            logging.warning(f"No sequences found in {pdb_file}")
            continue
            
        if chain_ids:
            # Output only requested chains in the order specified
            for chain_id in chain_ids:
                if chain_id in sequences:
                    seen_chains.add(chain_id)
                    # Without --per-chain every requested chain shares the file's name,
                    # which is what the refold's binder FASTAs rely on.
                    seq_id = f"{seq_id_base}_{chain_id}" if per_chain else f"{seq_id_base}"
                    output_lines.append(f">{seq_id}{score_string}")
                    output_lines.append(f"{sequences[chain_id]}")
                else:
                    logging.warning(f"Chain {chain_id} not found in {pdb_file}")
        else:
            # Output all chains, either combined or separate
            chain_ids_sorted = sorted(sequences.keys())

            if per_chain:
                # One record per chain and nothing else: --method fold reads a complex
                # as one record per chain, so the combined chain-break record below
                # would be folded as an extra, duplicate chain.
                for chain_id in chain_ids_sorted:
                    output_lines.append(f">{seq_id_base}_{chain_id}{score_string}")
                    output_lines.append(f"{sequences[chain_id]}")
            elif len(chain_ids_sorted) == 1:
                # Single chain, output without chain ID suffix
                chain_id = chain_ids_sorted[0]
                output_lines.append(f">{seq_id_base}{score_string}|chain={chain_id}")
                output_lines.append(f"{sequences[chain_id]}")
            else:
                # Multiple chains, output combined with * separator
                combined_seq = "*".join([sequences[c] for c in chain_ids_sorted])
                output_lines.append(f">{seq_id_base}{score_string}")
                output_lines.append(f"{combined_seq}")
                
                # Also output individual chains
                for chain_id in chain_ids_sorted:
                    seq_id = f"{seq_id_base}_{chain_id}"
                    output_lines.append(f">{seq_id}{score_string}")
                    output_lines.append(f"{sequences[chain_id]}")
    
    # A named chain that is nowhere in the input used to leave an empty FASTA and a
    # zero exit, which callers that pipe this into a spec turned into "seq": "".
    missing = [c for c in (chain_ids or []) if c not in seen_chains]
    if missing:
        raise SystemExit(
            f"ERROR: chain(s) {','.join(missing)} hold no amino-acid sequence in any "
            f"of the {len(pdb_files)} input structure(s). Check the chain id, and note "
            "that a nucleic acid, glycan, ligand or ion chain has no FASTA sequence."
        )

    # Write output
    output_text = "\n".join(output_lines) + "\n"

    if not output_file or output_file == "-":
        sys.stdout.write(output_text)
    else:
        with open(output_file, "w") as f:
            f.write(output_text)


def main():
    parser = argparse.ArgumentParser(
        description="Extract amino acid sequences from PDB/CIF files (can be gzipped)",
        allow_abbrev=False,
    )
    parser.add_argument(
        "files",
        nargs="+",
        help="PDB/CIF files or directories containing them",
    )
    parser.add_argument(
        "-o", "--output", help="Output file (default: stdout)", default="-"
    )
    parser.add_argument(
        "--chains",
        help="Chain ID(s) to extract (comma-separated for multiple chains)",
        default=None,
    )
    parser.add_argument(
        "--per-chain",
        action="store_true",
        help="One record per protein chain, named <file>_<chain>, and no combined "
        "chain-break record. This is the shape --method fold takes as a complex.",
    )
    parser.add_argument(
        "--prefer-entity-seq",
        action="store_true",
        help="For mmCIF inputs, extract full polypeptide sequences from _entity_poly_seq "
        "when present (preserving unobserved terminal/loop residues to match FOLD_SPEC).",
    )
    parser.add_argument(
        "--tsv",
        action="store_true",
        help="Output sequences TSV (filename, sequence, length, chain) instead of FASTA",
    )
    parser.add_argument(
        "--scores-table",
        help="TSV file containing scores to include in FASTA headers",
        default=None,
    )
    parser.add_argument(
        "--scores",
        help="Comma-separated list of score columns to include (default: pae_interaction,rg,length)",
        default="pae_interaction,rg,length",
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true",
        help="Enable verbose output",
    )
    args = parser.parse_args()

    log_level = logging.INFO if args.verbose else logging.WARNING
    logging.basicConfig(level=log_level, format="%(message)s", stream=sys.stderr)

    structure_files = expand_structure_inputs(args.files)
    chain_ids = None
    if args.chains:
        chain_ids = [c.strip() for c in args.chains.split(",") if c.strip()]

    if args.tsv:
        if args.scores_table:
            parser.error("--scores-table is only valid for FASTA output")
        if not chain_ids:
            parser.error("--tsv requires --chains")
        if len(chain_ids) != 1:
            parser.error("--tsv supports exactly one chain")
        n = write_sequences_tsv(structure_files, chain_ids[0], args.output)
        if args.verbose and args.output != "-":
            logging.info("Wrote %d rows to %s", n, args.output)
        return

    score_columns = None
    if args.scores_table:
        score_columns = [c.strip() for c in args.scores.split(",")]

    write_fasta(
        structure_files, chain_ids, args.output, args.scores_table, score_columns,
        per_chain=args.per_chain,
        prefer_entity_seq=args.prefer_entity_seq,
    )


if __name__ == "__main__":
    main()
