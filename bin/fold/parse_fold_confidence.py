#!/usr/bin/env python3
# /// script
# requires-python = ">=3.8"
# dependencies = [
#     "numpy",
# ]
# ///

"""
Parse a single fold.nf prediction's confidence output into ONE normalized TSV
row (written to stdout, with header) for the master fold_scores table.

Handles AF2 / RF3 / Protenix / AF3 / OpenFold3 / ESMFold2 / Chai-1 (Boltz keeps its own bin/parse_boltz_confidence.py,
which is shared with the Boltz refold modules). Emits the canonical, cross-engine
column schema: equivalent scores share a column name, plddt is rescaled to 0-1,
and asymmetric per-chain-pair scores are intentionally dropped (only overall /
"main" values are reported). Columns an engine does not report are left blank.

Sources per tool (verified against example fold-multimer results):
  af2 / af2_mono
           --pkl result_model_N.pkl (ptm, iptm, ranking_confidence, plddt[0-100])
           optional --ipsae-tsv (ipsae.py output; Type==min row)
           af2_mono reuses the AF2 pickle parser; the TSV tool column is af2_mono
  rf3      --json *_summary_confidences.json
           optional --ipsae-tsv from *_confidences.json + *_model.cif
  protenix --json *_summary_confidence_sample_N.json (plddt is 0-100)
           optional --ipsae-tsv from *_full_data_sample_N.json + *_sample_N.cif
  af3      --json *_seed-S_sample-N_summary_confidences.json (no pLDDT in it)
           optional --full-json *_confidences.json (atom_plddts [0-100], pae)
           optional --ipsae-tsv from *_confidences.json + *_model.cif
  openfold3
           --json *_seed_S_sample_N_confidences_aggregated.json
           optional --full-json *_confidences.json (per-atom plddt, pae)
           optional --ipsae-tsv from *_confidences.json + *_model.cif
  esmfold2 / esmfold2_fast
           --json *_seed_S_sample_N_summary_confidences.json (plddt already 0-1;
           no ranking score - ESMFold2 reports none)
           optional --full-json *_confidences.json (pae)
           optional --ipsae-tsv from *_confidences.json + *_model.cif
  chai1    as esmfold2 (run_chai1.py writes the same shape), plus ranking_score
           (Chai-1's aggregate_score) and has_clash
"""

import argparse
import csv
import json
import logging
import re
import string
import sys

# Canonical column order for every fold engine's row (see plans/fold-nf-scores-tsv.md).
# batch/msa_depth distinguish repeated (tool, id, model) rows across
# --n_predictions batches and --msa_subsample depth jobs; blank when fold.nf
# ran a single, unbatched, full-depth job.
COLUMNS = [
    "tool", "id", "model", "seed", "batch", "msa_depth", "original_file", "predictions_file",
    "ranking_score", "ptm", "iptm", "plddt", "pae", "pde", "has_clash",
    "ipsae", "ipsae_d0chn", "ipsae_d0dom", "pdockq", "pdockq2", "lis",
    "iptm_binder", "ipsae2",
]


def _num(x):
    """Coerce to float, or None if missing/non-numeric."""
    if x is None:
        return None
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def parse_af2(args):
    import pickle

    import numpy as np

    with open(args.pkl, "rb") as f:
        d = pickle.load(f)
    plddt = d.get("plddt")
    mean_plddt = float(np.mean(plddt)) / 100.0 if plddt is not None else None
    row = {
        "ranking_score": _num(d.get("ranking_confidence")),
        "ptm": _num(d.get("ptm")),
        "iptm": _num(d.get("iptm")),
        "plddt": mean_plddt,
    }
    if args.ipsae_tsv:
        row.update(_read_ipsae_min(args.ipsae_tsv, args.binder_chain))
    if args.ipsae2_tsv:
        row.update(_read_ipsae2(args.ipsae2_tsv, args.binder_chain))
    row["iptm_binder"] = _iptm_binder(d, args.binder_chain)
    return row



def _iptm_binder(d, binder_chain):
    """The best ipTM among the pairs involving the binder, from `chain_pair_iptm`.

    Whole-complex `iptm` averages every inter-chain pair, so a well-packed target
    assembly carries it whatever the binder does. A 6XNG refold measured `iptm` 0.83
    on a binder with no interface residues at all: the target's own three pairs scored
    0.86 to 0.92 and the three binder pairs scored 0. This column is the binder's own
    number, so the two can be read side by side rather than one standing in for the
    other.

    Best rather than worst, matching the ipSAE reduction: a binder designed against one
    face of an assembly is not a worse binder for ignoring the others. Empty for an
    engine that reports no per-pair matrix (AF2, RF3), and for a monomer.
    """
    matrix = d.get("chain_pair_iptm")
    if not matrix or not binder_chain:
        return None
    binders = {c for c in str(binder_chain).split(",") if c}
    if isinstance(matrix, dict):
        values = []
        for key, val in matrix.items():
            pair = [part.strip(" '\"") for part in str(key).strip("() ").split(",")]
            if len(pair) != 2:
                continue
            a, b = pair
            if a != b and ((a in binders) != (b in binders)):
                v = _num(val)
                if v is not None:
                    values.append(v)
        return max(values) if values else None
    # AF3 writes chain_ids per token (e.g. 570 entries for 7 chains); ESMFold2 writes one
    # per chain. Deduplicating in order gives the matrix axis labels for both, falling back
    # to positional A, B, C... when chain_ids is absent.
    raw_ids = d.get("chain_ids")
    if raw_ids:
        chain_ids = list(dict.fromkeys(raw_ids))
    elif len(matrix) <= len(string.ascii_uppercase):
        chain_ids = [string.ascii_uppercase[i] for i in range(len(matrix))]
    else:
        return None
    if len(chain_ids) != len(matrix):
        return None
    values = [
        _num(matrix[i][j])
        for i, a in enumerate(chain_ids)
        for j, b in enumerate(chain_ids)
        if i != j and ((a in binders) != (b in binders))
    ]
    values = [v for v in values if v is not None]
    return max(values) if values else None


def _read_ipsae_min(path, binder_chain=None):
    """Return the ipsae.py Type==min row's interface metrics, normalized.

    ipsae.py emits a leading blank line before the header and is whitespace
    (not strictly tab) delimited, so parse on any-whitespace after dropping
    blank lines.

    One Type==min row per chain pair, written in sorted pair order. Taking the
    first was right only while every complex had two chains: with a three-chain
    target the first pair is A-B, a target-target interface, so the scores would
    describe an interface the binder is not part of. With a binder chain given,
    the rows are narrowed to pairs that include it and the best one is taken.

    Best rather than worst: a binder that sits on one chain of a multi-chain
    target has no interface with the others, and ipsae.py scores a pair with no
    interface residues as exactly 0, so the worst pair would report 0 for every
    such binder. ipsae.py has no binder-versus-whole-target number to use instead.

    `binder_chain` may name several chains, comma-separated, for a multi-chain
    designed binder. Pairs internal to the binder are excluded: they describe how
    its own chains sit against each other, not how it docks the target.
    """
    with open(path) as f:
        lines = [ln for ln in f if ln.strip()]
    if not lines:
        return {}
    header = lines[0].split()
    rows = [dict(zip(header, ln.split())) for ln in lines[1:]]
    min_rows = [r for r in rows if r.get("Type") == "min"]
    if not min_rows:
        return {}
    binders = {c for c in str(binder_chain or "").split(",") if c}
    binder_rows = [
        r
        for r in min_rows
        if len(binders & {r.get("Chn1"), r.get("Chn2")}) == 1
    ]
    if binders and not binder_rows:
        logging.warning(
            "%s: no ipSAE rows pairing binder chain(s) %s with a target chain "
            "(chain pairs present: %s); leaving ipSAE metrics empty",
            path,
            ",".join(sorted(binders)),
            ", ".join(sorted({f"{r.get('Chn1')}-{r.get('Chn2')}" for r in min_rows})),
        )
        return {}
    # The best of the binder's interfaces. Without a binder chain the first row is
    # kept, as before - with two chains it is the only one.
    min_row = (
        max(binder_rows, key=lambda r: (_num(r.get("ipSAE")) is not None, _num(r.get("ipSAE")) or 0.0))
        if binder_rows
        else min_rows[0]
    )
    return {
        "ipsae": _num(min_row.get("ipSAE")),
        "ipsae_d0chn": _num(min_row.get("ipSAE_d0chn")),
        "ipsae_d0dom": _num(min_row.get("ipSAE_d0dom")),
        "pdockq": _num(min_row.get("pDockQ")),
        "pdockq2": _num(min_row.get("pDockQ2")),
        "lis": _num(min_row.get("LIS")),
    }


def _read_ipsae2(path, binder_chain=None):
    """Return DunbrackLab IPSAE2 score from its TSV output.

    When `binder_chain` is given, prefers the virtual-assembly row pairing
    `binder` (or the single binder chain) with `target` (or the single target
    chain), falling back to the best pairwise row across the binder boundary.
    Without `binder_chain`, returns the best `ipsae` across all reported pairs.
    """
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if not rows:
        return {"ipsae2": None}

    binders = {c.strip() for c in str(binder_chain or "").split(",") if c.strip()}
    if not binders:
        vals = [v for v in (_num(r.get("ipsae")) for r in rows) if v is not None]
        return {"ipsae2": max(vals) if vals else None}

    has_target_group = any(r.get("mol1") == "target" or r.get("mol2") == "target" for r in rows)

    def _is_binder_side(chn, mol):
        return mol == "binder" or (len(binders) == 1 and chn in binders)

    def _is_target_side(chn, mol):
        return mol == "target" or (not has_target_group and "+" not in chn and chn not in binders)

    assembly_vals = []
    cross_vals = []
    for r in rows:
        val = _num(r.get("ipsae"))
        if val is None:
            continue
        c1, c2 = r.get("chn1", ""), r.get("chn2", "")
        m1, m2 = r.get("mol1", ""), r.get("mol2", "")
        if (_is_binder_side(c1, m1) and _is_target_side(c2, m2)) or (
            _is_target_side(c1, m1) and _is_binder_side(c2, m2)
        ):
            assembly_vals.append(val)
        s1 = {x for x in c1.split("+") if x}
        s2 = {x for x in c2.split("+") if x}
        if s1 and s2 and ((s1 <= binders and not (s2 & binders)) or (s2 <= binders and not (s1 & binders))):
            cross_vals.append(val)

    chosen = assembly_vals if assembly_vals else cross_vals
    return {"ipsae2": max(chosen) if chosen else None}


def parse_rf3(args):
    with open(args.json) as f:
        d = json.load(f)
    row = {
        "ranking_score": _num(d.get("ranking_score")),
        "ptm": _num(d.get("ptm")),
        "iptm": _num(d.get("iptm")),
        "plddt": _num(d.get("overall_plddt")),  # already 0-1
        "pae": _num(d.get("overall_pae")),
        "pde": _num(d.get("overall_pde")),
        "has_clash": d.get("has_clash"),
    }
    if args.ipsae_tsv:
        row.update(_read_ipsae_min(args.ipsae_tsv, args.binder_chain))
    if args.ipsae2_tsv:
        row.update(_read_ipsae2(args.ipsae2_tsv, args.binder_chain))
    row["iptm_binder"] = _iptm_binder(d, args.binder_chain)
    return row


def parse_protenix(args):
    with open(args.json) as f:
        d = json.load(f)
    plddt = _num(d.get("plddt"))
    row = {
        "ranking_score": _num(d.get("ranking_score")),
        "ptm": _num(d.get("ptm")),
        "iptm": _num(d.get("iptm")),
        "plddt": plddt / 100.0 if plddt is not None else None,  # protenix is 0-100
        "pde": _num(d.get("gpde")),
        "has_clash": d.get("has_clash"),
    }
    if args.ipsae_tsv:
        row.update(_read_ipsae_min(args.ipsae_tsv, args.binder_chain))
    if args.ipsae2_tsv:
        row.update(_read_ipsae2(args.ipsae2_tsv, args.binder_chain))
    row["iptm_binder"] = _iptm_binder(d, args.binder_chain)
    return row


def parse_af3(args):
    import numpy as np

    with open(args.json) as f:
        d = json.load(f)
    has_clash = d.get("has_clash")
    row = {
        "ranking_score": _num(d.get("ranking_score")),
        "ptm": _num(d.get("ptm")),
        "iptm": _num(d.get("iptm")),
        "has_clash": bool(has_clash) if has_clash is not None else None,
    }
    if args.full_json:
        with open(args.full_json) as f:
            full = json.load(f)
        plddts = full.get("atom_plddts")
        if plddts:
            row["plddt"] = float(np.mean(plddts)) / 100.0  # af3 is 0-100
        pae = full.get("pae")
        if pae:
            row["pae"] = float(np.nanmean(np.asarray(pae, dtype=float)))
    if args.ipsae_tsv:
        row.update(_read_ipsae_min(args.ipsae_tsv, args.binder_chain))
    if args.ipsae2_tsv:
        row.update(_read_ipsae2(args.ipsae2_tsv, args.binder_chain))
    row["iptm_binder"] = _iptm_binder(d, args.binder_chain)
    return row


def _plddt_fraction(x):
    """Scale a mean pLDDT to 0-1, whichever scale the engine reports."""
    x = _num(x)
    if x is None:
        return None
    return x / 100.0 if x > 1.0 else x


def parse_openfold3(args):
    import numpy as np

    with open(args.json) as f:
        d = json.load(f)
    has_clash = _num(d.get("has_clash"))
    row = {
        "ranking_score": _num(d.get("sample_ranking_score")),
        "ptm": _num(d.get("ptm")),
        "iptm": _num(d.get("iptm")),
        "plddt": _plddt_fraction(d.get("avg_plddt")),
        "pde": _num(d.get("gpde")),
        "has_clash": bool(has_clash) if has_clash is not None else None,
    }
    if args.full_json:
        with open(args.full_json) as f:
            full = json.load(f)
        pae = full.get("pae")
        if pae:
            row["pae"] = float(np.nanmean(np.asarray(pae, dtype=float)))
    if args.ipsae_tsv:
        row.update(_read_ipsae_min(args.ipsae_tsv, args.binder_chain))
    if args.ipsae2_tsv:
        row.update(_read_ipsae2(args.ipsae2_tsv, args.binder_chain))
    row["iptm_binder"] = _iptm_binder(d, args.binder_chain)
    return row


def parse_esmfold2(args):
    import numpy as np

    with open(args.json) as f:
        d = json.load(f)
    has_clash = d.get("has_clash")
    row = {
        # ESMFold2 reports no ranking score or clash flag; Chai-1 reports both.
        "ranking_score": _num(d.get("ranking_score")),
        "has_clash": bool(has_clash) if has_clash is not None else None,
        "ptm": _num(d.get("ptm")),
        "iptm": _num(d.get("iptm")),
        "plddt": _plddt_fraction(d.get("plddt")),  # already 0-1 from run_esmfold2.py
    }
    if args.full_json:
        with open(args.full_json) as f:
            full = json.load(f)
        pae = full.get("pae")
        if pae:
            row["pae"] = float(np.nanmean(np.asarray(pae, dtype=float)))
    if args.ipsae_tsv:
        row.update(_read_ipsae_min(args.ipsae_tsv, args.binder_chain))
    if args.ipsae2_tsv:
        row.update(_read_ipsae2(args.ipsae2_tsv, args.binder_chain))
    row["iptm_binder"] = _iptm_binder(d, args.binder_chain)
    return row


PARSERS = {
    "af2": parse_af2,
    "af2_mono": parse_af2,  # same pickle schema; distinct tool tag in the TSV
    "rf3": parse_rf3,
    "protenix": parse_protenix,
    "af3": parse_af3,
    "openfold3": parse_openfold3,
    "esmfold2": parse_esmfold2,
    "esmfold2_fast": parse_esmfold2,  # same run_esmfold2.py output; distinct tool tag
    "chai1": parse_esmfold2,  # run_chai1.py writes the same shape
}


def _fmt(v):
    if v is None:
        return ""
    if isinstance(v, bool):
        return "true" if v else "false"
    return str(v)


def seed_from_model(model):
    """The seed an engine wrote into its own sample label, or "" if it wrote none.

    Every engine but Boltz and AF2 names each sample seed-<S>_sample-<N> (rf3, af3)
    or seed_<S>_sample_<N> (openfold3, chai1, esmfold2, protenix via
    foldNamingProtenixSeedBit). That label is per-structure, so it stays correct for a
    job handed a whole seed list, where the job-level --seed is the list rather than
    this sample's seed.

    Anchored on the whole label: when an engine's label cannot be parsed the subworkflows
    fall back to the file stem, which starts with the design id, and an id of
    "x_seed_7_binder" would otherwise be read as seed 7.
    """
    m = re.match(r"seed[-_](\d+)_sample[-_]\d+$", model or "")
    return m.group(1) if m else ""


def main():
    p = argparse.ArgumentParser(description="Parse a fold prediction's confidence to a normalized TSV row")
    p.add_argument("--tool", required=True, choices=list(PARSERS))
    p.add_argument("--id", required=True)
    p.add_argument("--model", required=True, help="per-structure index label")
    p.add_argument("--seed", default="", help="seed this prediction job ran with; used only "
                   "when the engine's sample label does not already carry one (Boltz, AF2)")
    p.add_argument("--batch", default="", help="fold.nf batch index (meta.fold_batch / af2_run); blank if unbatched")
    p.add_argument("--msa-depth", default="", help="fold.nf MSA subsample depth tag (meta.msa_depth_tag); blank if full-depth")
    p.add_argument("--original-file", default="", help="engine-native structure filename")
    p.add_argument("--predictions-file", default="", help="renamed name in fold/predictions/")
    p.add_argument("--json", help="confidence/summary JSON (rf3, protenix, af3, openfold3, esmfold2[_fast], chai1)")
    p.add_argument("--full-json", help="AF3 / OpenFold3 / ESMFold2 / Chai-1 *_confidences.json (per-atom pLDDT, PAE)")
    p.add_argument("--pkl", help="AF2 result_model_N.pkl")
    p.add_argument("--ipsae-tsv", help="ipsae.py output TSV (optional; Type==min row)")
    p.add_argument("--ipsae2-tsv", help="IPSAE2 output TSV (optional; virtual group/best interface ipsae)")
    p.add_argument(
        "--binder-chain",
        default="",
        help="Comma-separated binder chain id(s) in the prediction. Narrows the ipSAE "
        "Type==min rows to chain pairs crossing the binder-target boundary, and "
        "reports the best of them. Without it the first pair in the file is used, "
        "which is only the binder's pair when the complex has two chains.",
    )
    p.add_argument("--no-header", action="store_true", help="omit the header line (for concatenation)")
    args = p.parse_args()

    scores = PARSERS[args.tool](args)
    row = {c: "" for c in COLUMNS}
    row.update({
        "tool": args.tool,
        "id": args.id,
        "model": args.model,
        "seed": seed_from_model(args.model) or args.seed,
        "batch": args.batch,
        "msa_depth": args.msa_depth,
        "original_file": args.original_file,
        "predictions_file": args.predictions_file,
    })
    for k, v in scores.items():
        row[k] = _fmt(v)

    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    if not args.no_header:
        w.writerow(COLUMNS)
    w.writerow([row[c] for c in COLUMNS])


if __name__ == "__main__":
    main()
