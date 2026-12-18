#!/usr/bin/env python
# /// script
# requires-python = ">=3.10"
# dependencies = ["pytest", "gemmi"]
# ///

"""Tests for bin/refold/normalize_spec_cif.py."""

import gzip
import importlib.util
from pathlib import Path

import pytest

gemmi = pytest.importorskip("gemmi")

_MODPATH = Path(__file__).resolve().parents[2] / "bin" / "refold" / "normalize_spec_cif.py"
_spec = importlib.util.spec_from_file_location("normalize_spec_cif", _MODPATH)
nsc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(nsc)


def _add_protein_chain(model, chain_id: str, res_names: list[str], x_offset: float = 0.0):
    ch = gemmi.Chain(chain_id)
    for i, name in enumerate(res_names, start=1):
        res = gemmi.Residue()
        res.name = name
        res.seqid = gemmi.SeqId(i, " ")
        res.het_flag = "A"
        atom = gemmi.Atom()
        atom.name = "CA"
        atom.element = gemmi.Element("C")
        atom.pos = gemmi.Position(x_offset + i * 3.8, 0.0, 0.0)
        res.add_atom(atom)
        ch.add_residue(res)
    model.add_chain(ch)
    return ch


def _write_clean_homodimer(path: Path, trim_b: bool = False) -> None:
    st = gemmi.Structure()
    st.name = "dimer"
    model = gemmi.Model("1")
    full = ["ALA", "GLY", "SER", "VAL", "LEU"]
    _add_protein_chain(model, "A", full, 0.0)
    _add_protein_chain(model, "B", full[:-1] if trim_b else full, 50.0)
    st.add_model(model)
    st.setup_entities()
    for ent in st.entities:
        ent.full_sequence = full
    st.assign_label_seq_id()
    st.make_mmcif_document().write_file(str(path))


def test_clean_cif_copied_unchanged(tmp_path):
    src = tmp_path / "clean.cif"
    out = tmp_path / "out.cif"
    _write_clean_homodimer(src)
    rebuilt = nsc.normalize_spec_cif(src, out)
    assert rebuilt is False
    assert out.read_bytes() == src.read_bytes()


def test_clean_cif_gz_is_decompressed(tmp_path):
    raw = tmp_path / "clean.cif"
    gz = tmp_path / "clean.cif.gz"
    out = tmp_path / "out.cif"
    _write_clean_homodimer(raw)
    gz.write_bytes(gzip.compress(raw.read_bytes()))
    rebuilt = nsc.normalize_spec_cif(gz, out)
    assert rebuilt is False
    assert out.read_bytes() == raw.read_bytes()
    assert not out.read_bytes().startswith(b"\x1f\x8b")


def test_crystallographic_homodimer_with_terminal_gap_not_rebuilt(tmp_path):
    src = tmp_path / "gap_dimer.cif"
    out = tmp_path / "out.cif"
    _write_clean_homodimer(src, trim_b=True)
    rebuilt = nsc.normalize_spec_cif(src, out)
    assert rebuilt is False


def test_minimal_cif_without_entities_rebuilt(tmp_path):
    src = tmp_path / "minimal.cif"
    out = tmp_path / "out.cif"
    st = gemmi.Structure()
    st.name = "min"
    model = gemmi.Model("1")
    _add_protein_chain(model, "A", ["ALA", "GLY", "SER"], 0.0)
    st.add_model(model)
    st.make_mmcif_document().write_file(str(src))

    rebuilt = nsc.normalize_spec_cif(src, out)
    assert rebuilt is True
    st_out = gemmi.read_structure(str(out))
    assert len(st_out.entities) == 1
    assert st_out.entities[0].entity_type == gemmi.EntityType.Polymer


def test_corrupt_entity_grouping_rebuilt(tmp_path):
    src = tmp_path / "corrupt.cif"
    out = tmp_path / "out.cif"
    st = gemmi.Structure()
    st.name = "corrupt"
    model = gemmi.Model("1")
    _add_protein_chain(model, "A", ["ALA", "GLY", "SER"], 0.0)
    _add_protein_chain(model, "B", ["MET", "TRP", "PHE", "TYR"], 50.0)
    st.add_model(model)
    st.setup_entities()
    # Corrupt entity table: claim A and B belong to the same entity with A's sequence.
    st.entities[0].subchains = list(st.entities[0].subchains) + list(st.entities[1].subchains)
    st.entities[0].full_sequence = ["ALA", "GLY", "SER"]
    del st.entities[1]
    st.make_mmcif_document().write_file(str(src))

    rebuilt = nsc.normalize_spec_cif(src, out)
    assert rebuilt is True
    st_out = gemmi.read_structure(str(out))
    assert len(st_out.entities) == 2


def test_rebuild_with_struct_conn_preserves_connection(tmp_path):
    src = tmp_path / "with_conn.cif"
    out = tmp_path / "out.cif"
    st = gemmi.Structure()
    st.name = "with_conn"
    model = gemmi.Model("1")
    _add_protein_chain(model, "A", ["ASN", "GLY", "SER"], 0.0)
    g_chain = gemmi.Chain("E")
    res = gemmi.Residue()
    res.name = "NAG"
    res.seqid = gemmi.SeqId("1")
    atom = gemmi.Atom()
    atom.name = "C1"
    atom.element = gemmi.Element("C")
    atom.pos = gemmi.Position(1.4, 0.0, 0.0)
    res.add_atom(atom)
    g_chain.add_residue(res)
    model.add_chain(g_chain)
    st.add_model(model)
    conn = gemmi.Connection()
    conn.name = "covale1"
    conn.type = gemmi.ConnectionType.Covale
    conn.partner1 = gemmi.AtomAddress("A", gemmi.SeqId("1"), "ASN", "CA")
    conn.partner2 = gemmi.AtomAddress("E", gemmi.SeqId("1"), "NAG", "C1")
    st.connections.append(conn)
    st.make_mmcif_document().write_file(str(src))

    rebuilt = nsc.normalize_spec_cif(src, out)
    assert rebuilt is True
    st_out = gemmi.read_structure(str(out))
    assert len(st_out.connections) == 1
    assert st_out.connections[0].partner1.chain_name == "A"
    assert st_out.connections[0].partner2.chain_name == "E"


def test_rebuild_corrupt_polymer_preserves_multiresidue_glycan_subchain(tmp_path):
    """RFD4 6XNG regression: rebuilding corrupt polymer entities must keep NAG-NAG as one subchain."""
    src = tmp_path / "rfd4_glyco.cif"
    out = tmp_path / "out.cif"
    st = gemmi.Structure()
    st.name = "rfd4_glyco"
    model = gemmi.Model("1")
    _add_protein_chain(model, "B", ["VAL", "SER", "LYS"], 0.0)
    _add_protein_chain(model, "C", ["THR", "GLN", "VAL", "GLU", "GLN"], 20.0)
    g_chain = gemmi.Chain("E")
    for idx in (1, 2):
        res = gemmi.Residue()
        res.name = "NAG"
        res.seqid = gemmi.SeqId(str(idx))
        atom = gemmi.Atom()
        atom.name = "C1"
        atom.element = gemmi.Element("C")
        atom.pos = gemmi.Position(40.0 + idx * 1.4, 0.0, 0.0)
        res.add_atom(atom)
        g_chain.add_residue(res)
    model.add_chain(g_chain)
    st.add_model(model)
    st.setup_entities()
    for res in st[0]["E"]:
        res.subchain = "E"
    # Corrupt polymer entities: group B and C under one entity with B's sequence.
    st.entities[0].subchains = list(st.entities[0].subchains) + list(st.entities[1].subchains)
    st.entities[0].full_sequence = ["VAL", "SER", "LYS"]
    del st.entities[1]
    conn = gemmi.Connection()
    conn.name = "cov1"
    conn.type = gemmi.ConnectionType.Covale
    conn.partner1 = gemmi.AtomAddress("E", gemmi.SeqId("1"), "NAG", "C1")
    conn.partner2 = gemmi.AtomAddress("E", gemmi.SeqId("2"), "NAG", "C1")
    st.connections.append(conn)
    st.make_mmcif_document().write_file(str(src))

    rebuilt = nsc.normalize_spec_cif(src, out)
    assert rebuilt is True
    st_out = gemmi.read_structure(str(out))
    e_subchains = {res.subchain for res in st_out[0]["E"]}
    assert e_subchains == {"E"}, f"Expected single glycan subchain E, got {e_subchains}"
    poly_ents = [e for e in st_out.entities if e.entity_type == gemmi.EntityType.Polymer]
    assert len(poly_ents) == 2


def test_corrupt_entity_grouping_protein_and_dna_rebuilt_cleanly(tmp_path: Path) -> None:
    src = tmp_path / "rfd4_dna_corrupt.cif"
    out = tmp_path / "rfd4_dna_clean.cif"
    st = gemmi.Structure()
    st.name = "rfd4_dna"
    model = gemmi.Model("1")
    for cid, seq in (("J", ["SER", "GLU", "LEU"]), ("C", ["DT", "DA", "DC"]), ("D", ["DT", "DA", "DC"])):
        ch = gemmi.Chain(cid)
        for idx, rname in enumerate(seq, 1):
            res = gemmi.Residue()
            res.name = rname
            res.seqid = gemmi.SeqId(str(idx))
            atom = gemmi.Atom()
            atom.name = "CA" if cid == "J" else "C1'"
            atom.element = gemmi.Element("C")
            atom.pos = gemmi.Position(float(idx * 3), 0.0, 0.0)
            res.add_atom(atom)
            ch.add_residue(res)
        model.add_chain(ch)
    st.add_model(model)
    st.setup_entities()
    for ch in st[0]:
        for res in ch:
            res.subchain = ch.name
    # Corrupt: group protein J with DNA C and D under one PeptideL entity.
    st.entities.clear()
    bad_ent = gemmi.Entity("1")
    bad_ent.entity_type = gemmi.EntityType.Polymer
    bad_ent.polymer_type = gemmi.PolymerType.PeptideL
    bad_ent.subchains = ["J", "C", "D"]
    bad_ent.full_sequence = ["SER", "GLU", "LEU"]
    st.entities.append(bad_ent)
    st.make_mmcif_document().write_file(str(src))

    rebuilt = nsc.normalize_spec_cif(src, out)
    assert rebuilt is True
    st_out = gemmi.read_structure(str(out))
    by_type = {e.polymer_type: sorted(e.subchains) for e in st_out.entities if e.entity_type == gemmi.EntityType.Polymer}
    assert by_type.get(gemmi.PolymerType.PeptideL) == ["J"], by_type
    assert by_type.get(gemmi.PolymerType.Dna) == ["C", "D"], by_type


def test_rejects_binarycif_inputs_with_clear_error(tmp_path: Path) -> None:
    for name in ("target.bcif", "target.bcif.gz"):
        src = tmp_path / name
        src.write_bytes(b"not-real-bcif")
        with pytest.raises(ValueError, match="BinaryCIF input .* is not supported"):
            nsc.normalize_spec_cif(src, tmp_path / "out.cif")


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-q"]))
