#!/usr/bin/env python
# /// script
# requires-python = ">=3.9"
# dependencies = [
#     "pyyaml",
# ]
# ///

"""
Generic N-chain Boltz-2 YAML for the standalone fold.nf BOLTZ_FOLD subworkflow
(multimer). One `protein:` entry per input FASTA record (chain IDs A, B, C, ...
in file order), each with its own `msa:` path.

Kept separate from bin/create_boltz_yaml.py (which is hard-wired to the
target/binder two-body layout of the binder-design pipeline) so the fold.nf
complex path stays a clean N-record loop.

MSA pairing (ground truth, plans/fold-nf-multimer-paired-msa.md §0b): Boltz
dispatches the `msa:` file by extension (boltz/main.py:615) - a `.csv` with
columns exactly `key,sequence` (key == taxonomy id) is the offline-pairable
form, so bin/fold/msa_taxonomy.py --tool boltz renders one CSV per chain and we point
each chain's `msa:` at its CSV. With --use_msa_server, `msa:` is omitted
entirely and Boltz fetches + pairs its own MSA.

Homo-oligomers: pass the sequence as repeated FASTA records (one `protein:`
entry per copy, distinct chain IDs). A `count:`/id-list shorthand is deferred.
Boltz groups those copies by exact sequence and rejects the input unless every
copy names the same `msa` value, so identical chains are pointed at one shared
MSA (the first real file, otherwise one server MSA).

Templates: --templates is the directory written by bin/fold/match_templates.py.
Each chain's templates are looked up in its index.json by sequence md5 and pinned
to that chain (`chain_id`), so Boltz never assigns a target template to a binder.

Folding spec: --spec is the AlphaFold3-style JSON from REFOLD_SPEC/FOLD_SPEC,
holding everything the FASTA cannot say. Boltz takes all of it natively, so the
mapping is direct - `ligand: {ccd:}` or `{smiles:}`, `dna:`/`rna:` entries,
per-chain `modifications:`, and `constraints: - bond:` for covalent bonds. Boltz
documents `bond` as supported for CCD ligands and canonical residues only, so a
bond touching a SMILES ligand is dropped rather than written.
"""

import argparse
import csv
import hashlib
import json
import logging
import os
import string
import sys
from pathlib import Path
from typing import List, Optional, Sequence

import yaml  # type: ignore

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from fold_spec import build_overlay, parse_chain_list  # noqa: E402

log = logging.getLogger(__name__)


def parse_fasta_records(fasta_path: Path) -> List[str]:
    """Return one sequence string per FASTA record, in file order (no external deps)."""
    records: List[str] = []
    current: List[str] = []
    for line in fasta_path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current:
                records.append("".join(current))
                current = []
        else:
            current.append(line)
    if current:
        records.append("".join(current))
    return records


def csv_query(csv_path: Path) -> Optional[str]:
    """Row 0's sequence column - Boltz always treats a chain MSA's first row as
    the query (render_boltz_csv in bin/fold/msa_taxonomy.py), so this is the
    sequence Boltz will fold against for that chain.
    """
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            return row.get("sequence")
    return None


def _check_query(path: Path, seq: str, chain_index: int) -> None:
    # A mis-ordered bundle otherwise folds each chain with another chain's MSA
    # without any error from Boltz (this is the bug class fixed in commit 1ae37a8).
    if path.suffix.lower() != ".csv":
        return
    query = csv_query(path)
    if query is not None and query.upper() != seq.upper():
        raise ValueError(
            f"chain {chain_index}: first sequence in {path.name} does not match the FASTA "
            f"record - MSA files are not in chain order"
        )


# Sentinel for "msa key omitted" (Boltz default 0: auto / --use_msa_server).
# Distinct from the explicit single-sequence value "empty".
_MSA_OMITTED = object()


def _choose_shared_msa(specs: list):
    """Boltz cannot give two copies of one sequence different MSAs. A searched
    file beats a server MSA, which beats explicit single-sequence: dropping a
    real alignment for `empty` is the worse prediction.
    """
    for spec in specs:
        if spec is not _MSA_OMITTED and spec != "empty":
            return spec
    if any(spec is _MSA_OMITTED for spec in specs):
        return _MSA_OMITTED
    return "empty"


def _share_identical_sequence_msas(entries: list) -> None:
    groups: dict = {}
    for entry in entries:
        protein = entry["protein"]
        groups.setdefault(protein["sequence"], []).append(protein)

    for proteins in groups.values():
        if len(proteins) < 2:
            continue
        specs = [p["msa"] if "msa" in p else _MSA_OMITTED for p in proteins]
        unique: list = []
        for spec in specs:
            if spec not in unique:
                unique.append(spec)
        if len(unique) == 1:
            continue
        chosen = _choose_shared_msa(unique)
        chain_ids = ", ".join(p["id"][0] for p in proteins)
        label = "the MSA server" if chosen is _MSA_OMITTED else chosen
        print(
            f"Chains {chain_ids} share a sequence; Boltz requires one MSA, using {label}",
            file=sys.stderr,
        )
        for protein in proteins:
            if chosen is _MSA_OMITTED:
                protein.pop("msa", None)
            else:
                protein["msa"] = chosen


def spec_entries(overlay, on_unsupported: str = "error") -> tuple:
    """(extra `sequences:` entries, `constraints:` list) for a folding spec overlay."""
    entries = []
    smiles_chains = set()
    for ent in overlay.entities:
        if ent.kind in ("dna", "rna"):
            body = {"id": [ent.chain_id], "sequence": ent.sequence}
            if ent.modifications:
                body["modifications"] = [
                    {"position": pos, "ccd": code} for pos, code in ent.modifications
                ]
            entries.append({ent.kind: body})
        elif ent.kind == "ligand":
            body = {"id": [ent.chain_id]}
            if ent.ccd_codes:
                # A list is a multi-residue ligand (an N-glycan): Boltz indexes its
                # residues 1..N, which is the numbering the spec's bonds already use.
                body["ccd"] = ent.ccd_codes[0] if len(ent.ccd_codes) == 1 else list(ent.ccd_codes)
            elif ent.smiles:
                body["smiles"] = ent.smiles
                smiles_chains.add(ent.chain_id)
            else:
                msg = f"Boltz cannot represent ligand chain {ent.chain_id}: neither ccdCodes nor smiles specified"
                if on_unsupported == "error":
                    raise ValueError(
                        msg + ". Pass --drop_unsupported_entities (or --refold_drop_unsupported_entities) to omit it."
                    )
                log.warning("%s (dropping ligand)", msg)
                continue
            entries.append({"ligand": body})

    constraints = []
    for bond in overlay.bonds:
        if bond.chain_id1 in smiles_chains or bond.chain_id2 in smiles_chains:
            msg = (
                f"Boltz cannot represent covalent bond {bond.chain_id1}-{bond.chain_id2}: "
                f"bond constraints are supported for CCD ligands and canonical residues, not SMILES ligands"
            )
            if on_unsupported == "error":
                raise ValueError(
                    msg + ". Pass --drop_unsupported_entities (or --refold_drop_unsupported_entities) to omit the bond."
                )
            log.warning("%s (dropping bond)", msg)
            continue
        constraints.append({
            "bond": {
                "atom1": [bond.chain_id1, bond.res1, bond.atom1],
                "atom2": [bond.chain_id2, bond.res2, bond.atom2],
            }
        })
    return entries, constraints


def make_boltz_complex_yaml(
    fasta_path: Path,
    msa_paths: Optional[List[Path]] = None,
    use_msa_server: bool = False,
    templates_dir: Optional[str] = None,
    query_only_chains: Optional[List[str]] = None,
    template_chains: Optional[List[str]] = None,
    template_force: bool = False,
    template_threshold: float = 1.0,
    spec_path: Optional[Path] = None,
    on_unsupported: str = "error",
    n_target_chains: Optional[int] = None,
    spec_binder_chains: Optional[Sequence[str]] = None,
) -> dict:
    sequences = parse_fasta_records(fasta_path)
    if not sequences:
        raise ValueError(f"No FASTA records found in {fasta_path}")

    chain_ids = list(string.ascii_uppercase)
    if len(sequences) > len(chain_ids):
        raise ValueError(f"{fasta_path} has more than {len(chain_ids)} chains; not supported")

    if msa_paths and len(msa_paths) != len(sequences):
        raise ValueError(
            f"--msa got {len(msa_paths)} file(s) for {len(sequences)} chain(s); "
            f"pass exactly one MSA per chain in record order"
        )

    query_only = set(query_only_chains or [])

    entries = []
    for i, (chain_id, seq) in enumerate(zip(chain_ids, sequences)):
        protein = {"id": [chain_id], "sequence": seq}
        if chain_id in query_only:
            # Keep this chain query-only even under --use_msa_server, e.g. a
            # binder chain the caller does not want the MSA server to fetch
            # for (--create_binder_msa false).
            protein["msa"] = "empty"
        elif not use_msa_server and msa_paths:
            _check_query(msa_paths[i], seq, i)
            # Basename so fold.nf can overwrite the staged MSA in-task without
            # rewriting this YAML.
            protein["msa"] = os.path.basename(str(msa_paths[i]))
        entries.append({"protein": protein})

    _share_identical_sequence_msas(entries)

    overlay = None
    if spec_path is not None and Path(spec_path).exists() and Path(spec_path).stat().st_size > 0:
        overlay = build_overlay(
            json.loads(Path(spec_path).read_text()),
            sequences,
            n_target_chains=n_target_chains,
            spec_binder_chains=spec_binder_chains,
            require_target_match=True,
            on_unsupported=on_unsupported,
        )
        for entry in entries:
            cid = entry["protein"]["id"][0]
            if cid in overlay.modifications:
                entry["protein"]["modifications"] = [
                    {"position": pos, "ccd": code} for pos, code in overlay.modifications[cid]
                ]

    data = {"version": 1, "sequences": entries}

    if overlay is not None:
        extra, constraints = spec_entries(overlay, on_unsupported=on_unsupported)
        entries.extend(extra)
        if constraints:
            data["constraints"] = constraints

    if templates_dir:
        templates = chain_templates(
            templates_dir, chain_ids[: len(sequences)], sequences,
            template_chains, template_force, template_threshold,
        )
        if templates:
            data["templates"] = templates

    return data


def chain_templates(
    templates_dir: str,
    chain_ids: List[str],
    sequences: List[str],
    template_chains: Optional[List[str]],
    force: bool,
    threshold: float,
) -> List[dict]:
    index_path = Path(templates_dir) / "index.json"
    if not index_path.exists():
        return []
    index = json.loads(index_path.read_text())
    allowed = set(template_chains) if template_chains else set(chain_ids)
    entries = []
    for chain_id, seq in zip(chain_ids, sequences):
        if chain_id not in allowed:
            continue
        for hit in index.get(hashlib.md5(seq.upper().encode()).hexdigest(), []):
            entry = {
                "cif": os.path.join(templates_dir, hit["cif"]),
                "chain_id": chain_id,
                "template_id": hit["template_chain"],
            }
            if force:
                entry["force"] = True
                entry["threshold"] = threshold
            entries.append(entry)
    return entries


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--fasta", required=True, help="FASTA file (one record per chain)")
    parser.add_argument(
        "--msa",
        nargs="+",
        default=None,
        help="Per-chain MSA file(s) (.csv/.a3m) in record order (or a single file for a monomer)",
    )
    parser.add_argument("--templates", default=None, help="Optional matched-templates directory (bin/fold/match_templates.py)")
    parser.add_argument(
        "--template_chains",
        nargs="+",
        default=None,
        help="Chain ID(s) that may be templated (default: all)",
    )
    parser.add_argument("--template_force", action="store_true", help="Hold templated chains close to the template (Boltz force)")
    parser.add_argument("--template_threshold", type=float, default=1.0, help="Boltz force threshold in Angstrom (default: 1.0)")
    parser.add_argument("--use_msa_server", action="store_true", help="Omit msa: so Boltz fetches its own")
    parser.add_argument(
        "--query_only_chains",
        nargs="+",
        default=None,
        help="Chain ID(s) (e.g. B) to force msa: empty for, even under --use_msa_server",
    )
    parser.add_argument("--output_yaml", required=True, help="Output YAML path")
    parser.add_argument("--spec", default=None, help="AlphaFold3-style folding spec JSON (REFOLD_SPEC/FOLD_SPEC)")
    parser.add_argument(
        "--on-unsupported",
        dest="on_unsupported",
        choices=("error", "drop"),
        default="error",
        help="How to handle covalent bonds touching SMILES ligands unsupported by Boltz [default: error]",
    )
    parser.add_argument("--n-target-chains", dest="n_target_chains", type=int, default=None,
                        help="Number of leading target protein chains in --fasta when disambiguating spec chain roles")
    parser.add_argument("--spec-binder-chains", dest="spec_binder_chains", default=None,
                        help="Comma-separated binder chain ID(s) in --spec (empty string for target-only specs)")
    args = parser.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)

    data = make_boltz_complex_yaml(
        fasta_path=Path(args.fasta),
        msa_paths=[Path(p) for p in args.msa] if args.msa else None,
        use_msa_server=args.use_msa_server,
        templates_dir=args.templates,
        query_only_chains=args.query_only_chains,
        template_chains=args.template_chains,
        template_force=args.template_force,
        template_threshold=args.template_threshold,
        spec_path=Path(args.spec) if args.spec else None,
        on_unsupported=args.on_unsupported,
        n_target_chains=args.n_target_chains,
        spec_binder_chains=parse_chain_list(args.spec_binder_chains),
    )

    out = Path(args.output_yaml)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as f:
        yaml.dump(data, f, sort_keys=False)
    print(f"Wrote Boltz complex YAML ({len(data['sequences'])} chain(s)) to {out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
