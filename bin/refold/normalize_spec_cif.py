#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "gemmi",
# ]
# ///

"""
Normalize missing or inconsistent entity tables in mmCIFs before pxm gen-input.

Clean CIFs whose _entity and _entity_poly already agree with _atom_site are
copied unchanged so crystallographic annotations such as _struct_conn and
author/label numbering stay intact. Minimal CIFs (e.g. RosettaFold3) or
corrupted entity groupings (e.g. mixed polymer types or mismatched subchain
sequences under one entity) are rebuilt cleanly with gemmi.
"""

import argparse
import logging
import shutil
import sys
from pathlib import Path
from typing import Optional

import gemmi

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
log = logging.getLogger(__name__)


def _rebuild_reason(st: gemmi.Structure) -> Optional[str]:
    if not st.entities:
        return "no entities in structure"
    if len(st) == 0:
        return None
    subchains = {sc.subchain_id(): sc for ch in st[0] for sc in ch.subchains()}
    for ent in st.entities:
        if ent.entity_type != gemmi.EntityType.Polymer:
            continue
        observed_seqs = set()
        for sid in ent.subchains:
            sc = subchains.get(sid)
            if sc is None:
                continue
            poly_type = sc.check_polymer_type()
            if poly_type not in (gemmi.PolymerType.Unknown, ent.polymer_type):
                return f"entity {ent.name} subchain {sid} is {poly_type.name}, expected {ent.polymer_type.name}"
            observed_seqs.add(tuple(r.name for r in sc))
        if len(observed_seqs) > 1:
            return f"entity {ent.name} groups subchains with different residue sequences ({len(observed_seqs)} variants)"
    return None


def normalize_spec_cif(in_path: Path, out_path: Path) -> bool:
    """Copy in_path to out_path if entity tables are valid, else rebuild entities.

    Returns True when entities were rebuilt, False when copied unchanged.
    """
    st = gemmi.read_structure(str(in_path))
    reason = _rebuild_reason(st)
    if reason is None:
        if in_path.resolve() != out_path.resolve():
            shutil.copyfile(in_path, out_path)
        return False

    log.info("Rebuilding mmCIF entities for %s (%s)", in_path, reason)
    st.entities.clear()
    for model in st:
        for chain in model:
            for res in chain:
                res.entity_id = ""
                res.entity_type = gemmi.EntityType.Unknown

    st.add_entity_types(overwrite=True)

    for model in st:
        for chain in model:
            etypes = {res.entity_type for res in chain}
            if len(etypes) == 1:
                for res in chain:
                    res.subchain = chain.name

    st.assign_subchains(force=False)
    st.ensure_entities()
    st.deduplicate_entities()
    for idx, ent in enumerate(st.entities, 1):
        ent.name = str(idx)
    st.add_entity_ids(overwrite=True)
    st.assign_label_seq_id(force=True)

    doc = st.make_mmcif_document()
    doc.write_file(str(out_path))
    return True


def main() -> None:
    parser = argparse.ArgumentParser(description="Normalize mmCIF entity metadata for pxm gen-input.")
    parser.add_argument("input_cif", type=Path, help="Input structure in mmCIF format.")
    parser.add_argument("output_cif", type=Path, help="Output normalized mmCIF path.")
    args = parser.parse_args()
    normalize_spec_cif(args.input_cif, args.output_cif)


if __name__ == "__main__":
    main()
