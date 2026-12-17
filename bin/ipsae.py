#!/usr/bin/env python3
# /// script
# requires-python = ">=3.13"
# dependencies = [
#     "numpy",
# ]
# ///
#

# TODO: Consider using this fork: https://github.com/ullahsamee/IPSAE
#       and integrating this Boltz-2 support PR: https://github.com/DunbrackLab/IPSAE/pull/21
#       Not yet released - ipSAE_min code from Overath et al, 2025 https://www.biorxiv.org/content/10.1101/2025.08.14.670059v1.full
#       (could implement from description in paper)

# Based on: https://github.com/DunbrackLab/IPSAE
#
# Modified by Andrew Perry, 2025
# Added RosettaFold3 (rf3) support: AF3-shaped confidences, but pLDDT on 0-1,
# mmCIF atoms numbered from 0, and a single scalar iptm instead of chain_pair_iptm.
# Added OpenFold3 (openfold3) support: AF3-shaped per-atom pLDDT / token PAE in
# *_confidences.json, with chain_pair_iptm as a {"(A, B)": x} dict in the sibling
# *_confidences_aggregated.json.
#
# ipsae.py
# script for calculating the ipSAE score for scoring pairwise protein-protein interactions in AlphaFold2 and AlphaFold3 models
# https://www.biorxiv.org/content/10.1101/2025.02.10.637595v1

# Also calculates:
#    pDockQ: Bryant, Pozotti, and Eloffson. https://www.nature.com/articles/s41467-022-28865-w
#    pDockQ2: Zhu, Shenoy, Kundrotas, Elofsson. https://academic.oup.com/bioinformatics/article/39/7/btad424/7219714
#    LIS: Kim, Hu, Comjean, Rodiger, Mohr, Perrimon. https://www.biorxiv.org/content/10.1101/2024.02.19.580970v1

# Roland Dunbrack
# Fox Chase Cancer Center
# version 3
# April 6, 2025
# MIT license: script can be modified and redistributed for non-commercial and commercial use, as long as this information is reproduced.

# includes support for Boltz1 structures and structures with nucleic acids

# It may be necessary to install numpy with the following command:
#      pip install numpy

# Usage:

#  python ipsae.py <path_to_af2_pae_file>     <path_to_af2_pdb_file>     <pae_cutoff> <dist_cutoff>
#  python ipsae.py <path_to_af3_pae_file>     <path_to_af3_cif_file>     <pae_cutoff> <dist_cutoff>
#  python ipsae.py <path_to_boltz_pae_file>  <path_to_boltz_cif_file>  <pae_cutoff> <dist_cutoff>
#
# All output files will be in same path/folder as cif or pdb file

import argparse
import os
import math
import sys
import json
import numpy as np

np.set_printoptions(
    threshold=np.inf
)  # for printing out full numpy arrays for debugging

SUPPORTED_FORMATS = ("af2", "af3", "boltz", "rf3", "openfold3")


def unwrap_json_object(data):
    """Return a dict from JSON that may be wrapped as a one-element list.

    Native AlphaFold2 writes ``pae_model_*.json`` as
    ``[{predicted_aligned_error: [...], ...}]`` rather than a bare object.
    """
    if isinstance(data, list):
        if len(data) == 1 and isinstance(data[0], dict):
            return data[0]
        raise ValueError(
            "Expected a JSON object or a one-element list of objects, "
            f"got list of length {len(data)}"
        )
    if isinstance(data, dict):
        return data
    raise ValueError(f"Expected a JSON object, got {type(data).__name__}")


def normalize_token_pae_json(data: dict) -> dict:
    """Alias Protenix / OpenFold3 full-data keys onto the AF3/RF3 names ipSAE expects."""
    out = dict(data)
    if "atom_plddts" not in out and "atom_plddt" in out:
        out["atom_plddts"] = out["atom_plddt"]
    # OpenFold3's *_confidences.json calls its per-atom pLDDT plain "plddt".
    if "atom_plddts" not in out and "plddt" in out:
        out["atom_plddts"] = out["plddt"]
    if "pae" not in out and "token_pair_pae" in out:
        out["pae"] = out["token_pair_pae"]
    return out


def summary_confidences_path(pae_file_path: str) -> str | None:
    """Map an AF3/RF3 confidences JSON path to its summary_confidences sibling.

    Only the basename is rewritten — parent directories can themselves contain
    "confidences" (RF3 writes ``<id>_rf3/<id>_rf3_confidences.json``).
    """
    directory, name = os.path.split(pae_file_path)
    if "summary_confidences" in name:
        summary_name = name
    elif "full_data" in name:
        # AF3: full_data -> summary_confidences. Protenix uses the singular
        # summary_confidence in *_full_data_sample_N.json.
        af3_name = name.replace("full_data", "summary_confidences")
        ptx_name = name.replace("full_data", "summary_confidence")
        if os.path.exists(os.path.join(directory, af3_name)):
            summary_name = af3_name
        elif os.path.exists(os.path.join(directory, ptx_name)):
            summary_name = ptx_name
        else:
            summary_name = af3_name
    elif "confidences" in name:
        summary_name = name.replace("confidences", "summary_confidences")
    else:
        return None
    return os.path.join(directory, summary_name)


def openfold3_aggregated_path(pae_file_path: str) -> str | None:
    """Map an OpenFold3 ``*_confidences.json`` to its ``*_confidences_aggregated.json``."""
    directory, name = os.path.split(pae_file_path)
    if not name.endswith("_confidences.json"):
        return None
    return os.path.join(directory, name[: -len(".json")] + "_aggregated.json")


def openfold3_chain_pair_iptm(summary: dict, unique_chains) -> dict:
    """Symmetric chain-pair ipTM from OpenFold3's ``{"(A, B)": x}`` dict (zeros if absent)."""
    iptm = {c1: {c2: 0.0 for c2 in unique_chains if c2 != c1} for c1 in unique_chains}
    for key, value in (summary.get("chain_pair_iptm") or {}).items():
        parts = [p.strip() for p in key.strip("()").split(",")]
        if len(parts) != 2 or value is None:
            continue
        c1, c2 = parts
        if c1 in iptm and c2 in iptm[c1]:
            iptm[c1][c2] = iptm[c2][c1] = float(value)
    return iptm


def detect_cif_json_format(pae_file_path: str) -> str:
    """Distinguish RF3 / OpenFold3 from AF3: all pair an mmCIF model with a confidences JSON.

    AF3 summaries carry a per-chain-pair ``chain_pair_iptm`` matrix; RF3 writes a
    single interface-wide ``iptm`` scalar alongside chain_pair_pae/pde matrices.
    OpenFold3 is recognised by its ``*_confidences_aggregated.json`` sibling.
    """
    agg_path = openfold3_aggregated_path(pae_file_path)
    if agg_path is not None and os.path.exists(agg_path):
        return "openfold3"
    summary_path = summary_confidences_path(pae_file_path)
    if summary_path is None or not os.path.exists(summary_path):
        return "af3"
    try:
        with open(summary_path, "r") as file:
            summary = json.load(file)
    except (OSError, ValueError):
        return "af3"
    if "chain_pair_iptm" in summary:
        return "af3"
    if "chain_pair_pde" in summary or "overall_pde" in summary:
        return "rf3"
    return "af3"


def split_structure_name(struct_name: str):
    """Split a structure filename into (stem, is_mmcif) using its real extension.

    Substring tests like ``".cif" in struct_name`` are not safe here, because a
    filename may carry a structure extension in the middle of its name. The
    nf-binder-design rfd3 workflow produces exactly that: RFdiffusion3 emits
    backbones called ``<design>_model_0.cif``, the whole filename becomes the
    downstream design id, and Boltz then writes
    ``<design>_model_0.cif_b0_d1_model_0.pdb`` -- a PDB file whose name contains
    ".cif". A substring test calls that mmCIF, so no "_atom_site." header lines
    are ever parsed, ``atomsitefield_dict`` stays empty, and
    ``parse_cif_atom_line`` dies with ``KeyError: 'id'``.

    Returns None if the name has neither extension.
    """
    for ext, is_cif in ((".cif", True), (".pdb", False)):
        if struct_name.endswith(ext):
            return struct_name[: -len(ext)], is_cif
    return None



def resolve_input_format(input_format: str, struct_name: str, pae_file_path: str) -> str:
    """Resolve an explicit format request, or guess one from the input files."""
    if input_format not in ("auto",) + SUPPORTED_FORMATS:
        raise ValueError(
            f"Unknown input format {input_format!r}; "
            f"expected auto or one of {', '.join(SUPPORTED_FORMATS)}"
        )
    if input_format != "auto":
        return input_format

    if pae_file_path.endswith(".npz"):
        return "boltz"
    split = split_structure_name(struct_name)
    if split is not None:
        _, is_cif = split
        if is_cif and pae_file_path.endswith(".json"):
            return detect_cif_json_format(pae_file_path)
        if not is_cif:
            return "af2"
    raise ValueError(
        f"Cannot determine input format from structure {struct_name!r} "
        f"and PAE file {os.path.basename(pae_file_path)!r}"
    )


def main():
    parser = argparse.ArgumentParser(
        description="Calculate ipSAE score for scoring pairwise protein-protein interactions in AlphaFold2, AlphaFold3, and Boltz1 models.",
        epilog=(
            "Examples:\n"
            "  AF2:   python ipsae.py <path_to_pae_json_file> <path_to_pdb_file> <pae_cutoff> <dist_cutoff>\n"
            "         python ipsae.py RAF1_KSR1_scores_rank_001_alphafold2_multimer_v3_model_4_seed_003.json RAF1_KSR1_unrelaxed_rank_001_alphafold2_multimer_v3_model_4_seed_003.pdb 10 10\n"
            "  AF3:   python ipsae.py <path_to_pae_json_file> <path_to_mmcif_file> <pae_cutoff> <dist_cutoff>\n"
            "         python ipsae.py fold_aurka_tpx2_full_data_0.json fold_aurka_tpx2_model_0.cif 10 10\n"
            "  Boltz1/2: python ipsae.py <path_to_pae_npz_file> <path_to_structure_file> <pae_cutoff> <dist_cutoff>\n"
            "         python ipsae.py pae_AURKA_TPX2_model_0.npz AURKA_TPX2_model_0.cif 10 10\n"
            "         python ipsae.py pae_AURKA_TPX2_model_0.npz AURKA_TPX2_model_0.pdb 10 10"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "pae_file",
        help="Path to PAE file (JSON for AF2/AF3, NPZ for Boltz1/2)",
    )
    parser.add_argument(
        "structure_file",
        help="Path to structure file (PDB for AF2/Boltz1, CIF for AF3/Boltz1/2)",
    )
    parser.add_argument(
        "pae_cutoff",
        type=float,
        nargs="?",
        default=10.0,
        help="PAE cutoff value (default: 10.0)",
    )
    parser.add_argument(
        "dist_cutoff",
        type=float,
        nargs="?",
        default=10.0,
        help="Distance cutoff value (default: 10.0)",
    )
    parser.add_argument(
        "--format",
        choices=("auto",) + SUPPORTED_FORMATS,
        default="auto",
        help=(
            "Input format (default: auto from file extensions, with af3 vs rf3 "
            "decided by the summary_confidences contents, and openfold3 by a "
            "*_confidences_aggregated.json sibling). Use rf3 for RosettaFold3 "
            "and openfold3 for OpenFold3 confidences JSON."
        ),
    )
    parser.add_argument(
        "--update-summary",
        metavar="PATH",
        default=None,
        help="After computing scores, add ipsae_binder_target, ipsae_target_binder, ipsae_min to this summary JSON and save.",
    )
    parser.add_argument(
        "--binder-chain",
        default="A",
        help="Chain ID for binder (used with --update-summary). Default: A",
    )
    parser.add_argument(
        "--target-chain",
        default="B",
        help="Chain ID for target (used with --update-summary). Default: B",
    )

    args = parser.parse_args()

    pae_file_path = args.pae_file
    pdb_path = args.structure_file
    pae_cutoff = args.pae_cutoff
    dist_cutoff = args.dist_cutoff
    pae_string = str(int(pae_cutoff))
    if pae_cutoff < 10:
        pae_string = "0" + pae_string
    dist_string = str(int(dist_cutoff))
    if dist_cutoff < 10:
        dist_string = "0" + dist_string

    # pae_AURKA_TPX2_model_0.npz

    struct_name = os.path.basename(pdb_path)
    out_dir = os.path.dirname(pdb_path)

    split = split_structure_name(struct_name)
    if split is None:
        print("Wrong PDB or PAE file type ", pdb_path)
        sys.exit()
    name_stem, cif = split

    pdb_stem = os.path.join(out_dir, name_stem) if out_dir else name_stem
    path_stem = f"{pdb_stem}_{pae_string}_{dist_string}"

    # One flag per predictor; rf3 / openfold3 are peers of af2/af3/boltz, not modes of af3.
    fmt = resolve_input_format(args.format, struct_name, pae_file_path)
    af2 = fmt == "af2"
    af3 = fmt == "af3"
    boltz = fmt == "boltz"
    rf3 = fmt == "rf3"
    of3 = fmt == "openfold3"

    file_path = path_stem + "_ipsae.tsv"
    file2_path = path_stem + "_ipsae_byres.tsv"
    pml_path = path_stem + ".pml"
    OUT = open(file_path, "w")
    PML = open(pml_path, "w")
    OUT2 = open(file2_path, "w")

    # Define the ptm and d0 functions
    def ptm_func(x, d0):
        return 1.0 / (1 + (x / d0) ** 2.0)

    ptm_func_vec = np.vectorize(ptm_func)  # vector version

    # Define the d0 functions for numbers and arrays; minimum value = 1.0; from Yang and Skolnick, PROTEINS: Structure, Function, and Bioinformatics 57:702–710 (2004)
    def calc_d0(L, pair_type):
        L = float(L)
        if L < 27:
            L = 27
        min_value = 1.0
        if pair_type == "nucleic_acid":
            min_value = 2.0
        d0 = 1.24 * (L - 15) ** (1.0 / 3.0) - 1.8
        return max(min_value, d0)

    def calc_d0_array(L, pair_type):
        # Convert L to a NumPy array if it isn't already one (enables flexibility in input types)
        L = np.array(L, dtype=float)
        L = np.maximum(27, L)
        min_value = 1.0

        if pair_type == "nucleic_acid":
            min_value = 2.0

        # Calculate d0 using the vectorized operation
        return np.maximum(min_value, 1.24 * (L - 15) ** (1.0 / 3.0) - 1.8)

    # Define the parse_atom_line function for PDB lines (by column) and mmCIF lines (split by white_space)
    # parsed_line = parse_atom_line(line)
    # line = "ATOM    123  CA  ALA A  15     11.111  22.222  33.333  1.00 20.00           C"
    def parse_pdb_atom_line(line):
        atom_num = line[6:11].strip()
        atom_name = line[12:16].strip()
        residue_name = line[17:20].strip()
        chain_id = line[21].strip()
        residue_seq_num = line[22:26].strip()
        x = line[30:38].strip()
        y = line[38:46].strip()
        z = line[46:54].strip()

        # Convert string numbers to integers or floats as appropriate
        atom_num = int(atom_num)
        residue_seq_num = int(residue_seq_num)
        x = float(x)
        y = float(y)
        z = float(z)

        return {
            "atom_num": atom_num,
            "atom_name": atom_name,
            "residue_name": residue_name,
            "chain_id": chain_id,
            "residue_seq_num": residue_seq_num,
            "x": x,
            "y": y,
            "z": z,
        }

    def parse_cif_atom_line(line, fielddict):
        # for parsing AF3 and Boltz1 mmCIF files
        # ligands do not have residue numbers but modified residues do. Return "None" for ligand.
        # AF3 mmcif lines
        # 0      1   2   3     4  5  6 7  8  9  10      11     12      13   14    15 16 17
        # ATOM   1294 N   N     . ARG A 1 159 ? 5.141   -14.096 10.526  1.00 95.62 159 A 1
        # ATOM   1295 C   CA    . ARG A 1 159 ? 4.186   -13.376 11.366  1.00 96.27 159 A 1
        # ATOM   1296 C   C     . ARG A 1 159 ? 2.976   -14.235 11.697  1.00 96.42 159 A 1
        # ATOM   1297 O   O     . ARG A 1 159 ? 2.654   -15.174 10.969  1.00 95.46 159 A 1
        # ...
        # HETATM 1305 N   N     . TPO A 1 160 ? 2.328   -13.853 12.742  1.00 96.42 160 A 1
        # HETATM 1306 C   CA    . TPO A 1 160 ? 1.081   -14.560 13.218  1.00 96.78 160 A 1
        # HETATM 1307 C   C     . TPO A 1 160 ? -2.115  -11.668 12.263  1.00 96.19 160 A 1
        # HETATM 1308 O   O     . TPO A 1 160 ? -1.790  -11.556 11.113  1.00 95.75 160 A 1
        # ...
        # HETATM 2608 P   PG    . ATP C 3 .   ? -6.858  4.182   10.275  1.00 84.94 1   C 1
        # HETATM 2609 O   O1G   . ATP C 3 .   ? -6.178  5.238   11.074  1.00 75.56 1   C 1
        # HETATM 2610 O   O2G   . ATP C 3 .   ? -5.889  3.166   9.748   1.00 75.15 1   C 1
        # ...
        # HETATM 2639 MG  MG    . MG  D 4 .   ? -7.262  2.709   4.825   1.00 91.47 1   D 1
        # HETATM 2640 MG  MG    . MG  E 5 .   ? -4.994  2.251   8.755   1.00 85.96 1   E 1

        # Boltz1 mmcif files (in non-standard order))
        # _atom_site.group_PDB
        # _atom_site.id
        # _atom_site.type_symbol
        # _atom_site.label_atom_id
        # _atom_site.label_alt_id
        # _atom_site.label_comp_id
        # _atom_site.label_seq_id
        # _atom_site.auth_seq_id
        # _atom_site.pdbx_PDB_ins_code
        # _atom_site.label_asym_id
        # _atom_site.Cartn_x
        # _atom_site.Cartn_y
        # _atom_site.Cartn_z
        # _atom_site.occupancy
        # _atom_site.label_entity_id
        # _atom_site.auth_asym_id
        # _atom_site.auth_comp_id
        # _atom_site.B_iso_or_equiv
        # _atom_site.pdbx_PDB_model_num
        # 0     1     2  3     4   5   6    7   8  9  10          11         12       13  14 15 16  17 18
        # ATOM   2652  N  N     . ASN  43   43   ?  B  10.83538   6.06359    18.45139   1  2  B  ASN  1  1
        # ATOM   2653  C  CA    . ASN  43   43   ?  B  10.76295   5.07366    19.53232   1  2  B  ASN  1  1
        # ATOM   2654  C  C     . ASN  43   43   ?  B  11.21770   5.64437    20.88774   1  2  B  ASN  1  1
        # ATOM   2655  O  O     . ASN  43   43   ?  B  12.06730   6.51688    20.91168   1  2  B  ASN  1  1
        # ATOM   2656  C  CB    . ASN  43   43   ?  B  11.60137   3.84778    19.19481   1  2  B  ASN  1  1
        # ATOM   2657  C  CG    . ASN  43   43   ?  B  10.96208   3.03997    18.07013   1  2  B  ASN  1  1
        # ATOM   2658  O  OD1   . ASN  43   43   ?  B  9.79094    3.17033    17.81165   1  2  B  ASN  1  1
        # ATOM   2659  N  ND2   . ASN  43   43   ?  B  11.77101   2.23791    17.39764   1  2  B  ASN  1  1
        # HETATM 2660  P  PG    . ATP  .    1    ?  C  -8.79525   6.04621    -4.99212   1  3  C  ATP  1  1
        # HETATM 2661  O  O1G   . ATP  .    1    ?  C  -10.01901  6.83468    -5.24825   1  3  C  ATP  1  1
        # HETATM 2662  O  O2G   . ATP  .    1    ?  C  -9.03047   4.56941    -4.85246   1  3  C  ATP  1  1
        # HETATM 2663  O  O3G   . ATP  .    1    ?  C  -7.97335   6.60305    -3.86656   1  3  C  ATP  1  1
        # HETATM 2664  P  PB    . ATP  .    1    ?  C  -6.63618   7.04315    -6.56073   1  3  C  ATP  1  1
        # HETATM 2665  O  O1B   . ATP  .    1    ?  C  -7.04640   8.36577    -7.14326   1  3  C  ATP  1  1
        # HETATM 2666  O  O2B   . ATP  .    1    ?  C  -5.79036   7.13926    -5.33995   1  3  C  ATP  1  1

        linelist = line.split()
        atom_num = linelist[fielddict["id"]]
        atom_name = linelist[fielddict["label_atom_id"]]
        residue_name = linelist[fielddict["label_comp_id"]]
        chain_id = linelist[fielddict["label_asym_id"]]
        residue_seq_num = linelist[fielddict["label_seq_id"]]
        x = linelist[fielddict["Cartn_x"]]
        y = linelist[fielddict["Cartn_y"]]
        z = linelist[fielddict["Cartn_z"]]

        if residue_seq_num == ".":
            return None  # ligand atom

        # Convert string numbers to integers or floats as appropriate
        atom_num = int(atom_num)
        residue_seq_num = int(residue_seq_num)
        x = float(x)
        y = float(y)
        z = float(z)

        return {
            "atom_num": atom_num,
            "atom_name": atom_name,
            "residue_name": residue_name,
            "chain_id": chain_id,
            "residue_seq_num": residue_seq_num,
            "x": x,
            "y": y,
            "z": z,
        }

    # Function for printing out residue numbers in PyMOL scripts
    def contiguous_ranges(numbers):
        if not numbers:  # Check if the set is empty
            return

        sorted_numbers = sorted(numbers)  # Sort the numbers
        start = sorted_numbers[0]
        end = start
        ranges = []  # List to store ranges

        def format_range(start, end):
            if start == end:
                return f"{start}"
            else:
                return f"{start}-{end}"

        for number in sorted_numbers[1:]:
            if number == end + 1:
                end = number
            else:
                ranges.append(format_range(start, end))
                start = end = number

        # Append the last range after the loop
        ranges.append(format_range(start, end))

        # Join all ranges with a plus sign and print the result
        string = "+".join(ranges)
        return string

    # Initializes a nested dictionary with all values set to 0
    def init_chainpairdict_zeros(chainlist):
        return {
            chain1: {chain2: 0 for chain2 in chainlist if chain1 != chain2}
            for chain1 in chainlist
        }

    # Initializes a nested dictionary with NumPy arrays of zeros of a specified size
    def init_chainpairdict_npzeros(chainlist, arraysize):
        return {
            chain1: {
                chain2: np.zeros(arraysize) for chain2 in chainlist if chain1 != chain2
            }
            for chain1 in chainlist
        }

    # Initializes a nested dictionary with empty sets.
    def init_chainpairdict_set(chainlist):
        return {
            chain1: {chain2: set() for chain2 in chainlist if chain1 != chain2}
            for chain1 in chainlist
        }

    def classify_chains(chains, residue_types):
        nuc_residue_set = {"DA", "DC", "DT", "DG", "A", "C", "U", "G"}
        chain_types = {}

        # Get unique chains and iterate over them
        unique_chains = np.unique(chains)
        for chain in unique_chains:
            # Find indices where the current chain is located
            indices = np.where(chains == chain)[0]
            # Get the residues for these indices
            chain_residues = residue_types[indices]
            # Count nucleic acid residues
            nuc_count = sum(residue in nuc_residue_set for residue in chain_residues)

            # Determine if the chain is a nucleic acid or protein
            chain_types[chain] = "nucleic_acid" if nuc_count > 0 else "protein"

        return chain_types

    # Load residues from AlphaFold PDB or mmCIF file into lists; each residue is a dictionary
    # Read PDB file to get CA coordinates, chainids, and residue numbers
    # Convert to np arrays, and calculate distances
    residues = []
    cb_residues = []
    chains = []
    atom_num_base = None  # lowest atom serial in the file; see CA_atom_num below
    atomsitefield_num = 0
    atomsitefield_dict = (
        {}
    )  # contains order of atom_site fields in mmCIF files; handles any mmCIF field order

    # For af3 and boltz: need mask to identify CA atom tokens in plddt vector and pae matrix;
    # Skip ligand atom tokens and non-CA-atom tokens in PTMs (those not in residue_set)
    token_mask = list()
    token_mask_covale = list()
    covale_residues = set()
    struct_conn_fields = {}
    in_struct_conn = False
    residue_set = {
        "ALA",
        "ARG",
        "ASN",
        "ASP",
        "CYS",
        "GLN",
        "GLU",
        "GLY",
        "HIS",
        "ILE",
        "LEU",
        "LYS",
        "MET",
        "PHE",
        "PRO",
        "SER",
        "THR",
        "TRP",
        "TYR",
        "VAL",
        "DA",
        "DC",
        "DT",
        "DG",
        "A",
        "C",
        "U",
        "G",
    }

    nuc_residue_set = {"DA", "DC", "DT", "DG", "A", "C", "U", "G"}

    with open(pdb_path, "r") as PDB:
        for line in PDB:

            if cif and rf3:
                if line.startswith("_struct_conn."):
                    fieldname = line.strip().split(".")[1]
                    struct_conn_fields[fieldname] = len(struct_conn_fields)
                    in_struct_conn = True
                    continue
                if in_struct_conn:
                    stripped = line.strip()
                    if not stripped or stripped.startswith("#") or stripped.startswith("_") or stripped.startswith("loop_"):
                        in_struct_conn = False
                    else:
                        parts = stripped.split()
                        if (
                            "conn_type_id" in struct_conn_fields
                            and len(parts) > max(struct_conn_fields.values())
                            and parts[struct_conn_fields["conn_type_id"]] == "covale"
                        ):
                            c1 = parts[struct_conn_fields["ptnr1_label_asym_id"]]
                            c2 = parts[struct_conn_fields["ptnr2_label_asym_id"]]
                            if c1 != c2:
                                for ck, sk in (
                                    ("ptnr1_label_asym_id", "ptnr1_label_seq_id"),
                                    ("ptnr2_label_asym_id", "ptnr2_label_seq_id"),
                                ):
                                    if sk in struct_conn_fields and parts[struct_conn_fields[sk]].isdigit():
                                        covale_residues.add((parts[struct_conn_fields[ck]], int(parts[struct_conn_fields[sk]])))
                        continue

            if line.startswith("_atom_site."):
                line = line.strip()
                (atomsite, fieldname) = line.split(".")
                atomsitefield_dict[fieldname] = atomsitefield_num
                atomsitefield_num += 1

            if line.startswith("ATOM") or line.startswith("HETATM"):
                if cif:
                    atom = parse_cif_atom_line(line, atomsitefield_dict)
                else:
                    atom = parse_pdb_atom_line(line)
                if atom is None:  # ligand atom
                    token_mask.append(0)
                    token_mask_covale.append(0)
                    continue

                if atom_num_base is None or atom["atom_num"] < atom_num_base:
                    atom_num_base = atom["atom_num"]

                # Restrict C1'/C3' to nucleic acids and exclude calcium ions (resname CA)
                # so numbered HETATM ligands/glycans (e.g. NAG C1/C3, V8P C10..C18) are not
                # misclassified as polymer residues.
                is_ca = atom["atom_name"] == "CA" and atom["residue_name"] != "CA"
                is_na_c1 = atom["residue_name"] in nuc_residue_set and "C1'" in atom["atom_name"]
                is_na_c3 = atom["residue_name"] in nuc_residue_set and "C3'" in atom["atom_name"]

                if is_ca or is_na_c1:
                    token_mask.append(1)
                    token_mask_covale.append(1)
                    residues.append(
                        {
                            "atom_num": atom["atom_num"],
                            "coor": np.array([atom["x"], atom["y"], atom["z"]]),
                            "res": atom["residue_name"],
                            "chainid": atom["chain_id"],
                            "resnum": atom["residue_seq_num"],
                            "residue": f"{atom['residue_name']:3}   {atom['chain_id']:3} {atom['residue_seq_num']:4}",
                        }
                    )
                    chains.append(atom["chain_id"])

                if (
                    (atom["atom_name"] == "CB" and atom["residue_name"] != "CB")
                    or is_na_c3
                    or (atom["residue_name"] == "GLY" and atom["atom_name"] == "CA")
                ):
                    cb_residues.append(
                        {
                            "atom_num": atom["atom_num"],
                            "coor": np.array([atom["x"], atom["y"], atom["z"]]),
                            "res": atom["residue_name"],
                            "chainid": atom["chain_id"],
                            "resnum": atom["residue_seq_num"],
                            "residue": f"{atom['residue_name']:3}   {atom['chain_id']:3} {atom['residue_seq_num']:4}",
                        }
                    )

                # add non-CA atoms of ligands/PTMs to tokens (as 0), whether labeled as "HETATM" (af3) or as "ATOM" (boltz)
                if not is_ca and not is_na_c1:
                    if atom["residue_name"] not in residue_set:
                        token_mask.append(0)
                        token_mask_covale.append(0)
                    elif (atom["chain_id"], atom["residue_seq_num"]) in covale_residues:
                        # RF3 atomizes standard polymer residues involved in inter-chain covalent bonds
                        token_mask_covale.append(0)

    # Convert structure information to numpy arrays
    numres = len(residues)
    # Indices into the atom_plddts array, which is ordered as the file's atoms.
    # AF3 numbers mmCIF atoms from 1 but RF3 numbers them from 0, so take the
    # base from the file rather than assuming either.
    if atom_num_base is None:
        atom_num_base = 1
    CA_atom_num = np.array([res["atom_num"] - atom_num_base for res in residues])
    CB_atom_num = np.array([res["atom_num"] - atom_num_base for res in cb_residues])
    coordinates = np.array([res["coor"] for res in cb_residues])
    chains = np.array(chains)
    unique_chains = np.unique(chains)
    token_array = np.array(token_mask)
    ntokens = np.sum(token_array)
    residue_types = np.array([res["res"] for res in residues])

    # chain types (nucleic acid (NA) or protein) and chain_pair_types ('nucleic_acid' if either chain is NA) for d0 calculation
    # arbitrarily setting d0 to 2.0 for NA/protein or NA/NA chain pairs (approximately 21 base pairs)
    d0_nucleic_acid = 2.0
    chain_dict = classify_chains(chains, residue_types)
    chain_pair_type = init_chainpairdict_zeros(unique_chains)
    for chain1 in unique_chains:
        for chain2 in unique_chains:
            if chain1 == chain2:
                continue
            if (
                chain_dict[chain1] == "nucleic_acid"
                or chain_dict[chain2] == "nucleic_acid"
            ):
                chain_pair_type[chain1][chain2] = "nucleic_acid"
            else:
                chain_pair_type[chain1][chain2] = "protein"

    # Calculate distance matrix using NumPy broadcasting
    distances = np.sqrt(
        ((coordinates[:, np.newaxis, :] - coordinates[np.newaxis, :, :]) ** 2).sum(
            axis=2
        )
    )

    # Load AF2, AF3, RF3, or BOLTZ1 data and extract plddt and pae_matrix (and ptm_matrix if available)
    if af2:

        if os.path.exists(pae_file_path):
            if pae_file_path.endswith(".pkl"):
                data = np.load(pae_file_path, allow_pickle=True)
            else:
                with open(pae_file_path, "r") as file:
                    data = json.load(file)

            if not isinstance(data, dict):
                data = unwrap_json_object(data)

            if "iptm" in data:
                iptm_af2 = float(data["iptm"])
            else:
                iptm_af2 = -1.0
            if "ptm" in data:
                ptm_af2 = float(data["ptm"])
            else:
                ptm_af2 = -1.0

            if "plddt" in data:
                plddt = np.array(data["plddt"])
                cb_plddt = np.array(data["plddt"])  # for pDockQ
            else:
                plddt = np.zeros(numres)
                cb_plddt = np.zeros(numres)

            if "pae" in data:
                pae_matrix = np.array(data["pae"])
            elif "predicted_aligned_error" in data:
                pae_matrix = np.array(data["predicted_aligned_error"])
            else:
                print(
                    "no PAE data in AF2 json file "
                    "(expected 'pae' or 'predicted_aligned_error'); quitting"
                )
                sys.exit()

        else:
            print("AF2 PAE file does not exist: ", pae_file_path)
            sys.exit()

    if boltz:
        # Boltz1 filenames:
        # AURKA_TPX2_model_0.cif
        # confidence_AURKA_TPX2_model_0.json
        # pae_AURKA_TPX2_model_0.npz
        # plddt_AURKA_TPX2_model_0.npz

        plddt_file_path = pae_file_path.replace("pae", "plddt")
        if os.path.exists(plddt_file_path):
            data_plddt = np.load(plddt_file_path)
            plddt_boltz = np.array(100.0 * data_plddt["plddt"])
            plddt = plddt_boltz[np.ix_(token_array.astype(bool))]
            cb_plddt = plddt_boltz[np.ix_(token_array.astype(bool))]
        else:
            plddt = np.zeros(ntokens)
            cb_plddt = np.zeros(ntokens)

        if os.path.exists(pae_file_path):
            data_pae = np.load(pae_file_path)
            pae_matrix_boltz = np.array(data_pae["pae"])
            pae_matrix = pae_matrix_boltz[
                np.ix_(token_array.astype(bool), token_array.astype(bool))
            ]

        else:
            print("Boltz1 PAE file does not exist: ", pae_file_path)
            sys.exit()

        summary_file_path = pae_file_path.replace("pae", "confidence")
        summary_file_path = summary_file_path.replace(".npz", ".json")
        iptm_boltz = {
            chain1: {chain2: 0 for chain2 in unique_chains if chain1 != chain2}
            for chain1 in unique_chains
        }
        if os.path.exists(summary_file_path):
            with open(summary_file_path, "r") as file:
                data_summary = json.load(file)

                boltz_chain_pair_iptm_data = data_summary["pair_chains_iptm"]
                for chain1 in unique_chains:
                    nchain1 = ord(chain1) - ord("A")  # map A,B,C... to 0,1,2...
                    for chain2 in unique_chains:
                        if chain1 == chain2:
                            continue
                        nchain2 = ord(chain2) - ord("A")
                        iptm_boltz[chain1][chain2] = boltz_chain_pair_iptm_data[
                            str(nchain1)
                        ][str(nchain2)]
        else:
            print("Boltz1 summary file does not exist: ", summary_file_path)

    if af3 or rf3 or of3:
        # RF3 and OpenFold3 write AF3-shaped confidences, so the per-atom pLDDT /
        # PAE parsing is shared; only the summary ipTM (below) and the pLDDT scale
        # differ.
        # Example Alphafold3 server filenames
        #   fold_aurka_0_tpx2_0_full_data_0.json
        #   fold_aurka_0_tpx2_0_summary_confidences_0.json
        #   fold_aurka_0_tpx2_0_model_0.cif
        # Example AlphaFold3 downloadable code filenames
        #   confidences.json
        #   summary_confidences.json
        #   model1.cif
        # Example RF3 filenames
        #   <id>_confidences.json
        #   <id>_summary_confidences.json
        #   <id>_model.cif
        label = "RF3" if rf3 else ("OpenFold3" if of3 else "AF3")
        if os.path.exists(pae_file_path):
            with open(pae_file_path, "r") as file:
                data = json.load(file)
        else:
            print(f"{label} PAE file does not exist: ", pae_file_path)
            sys.exit()

        data = normalize_token_pae_json(data)
        atom_plddts = np.array(data["atom_plddts"])
        # RF3 and Protenix report per-atom pLDDT on 0-1; AF3 uses 0-100.
        if atom_plddts.size and np.nanmax(atom_plddts) <= 1.0:
            atom_plddts = atom_plddts * 100.0
        plddt = atom_plddts[CA_atom_num]  # pull out residue plddts from Calpha atoms
        cb_plddt = atom_plddts[
            CB_atom_num
        ]  # pull out residue plddts from Cbeta atoms for pDockQ

        # Get pairwise residue PAE matrix by identifying one token per protein residue.
        # Modified residues have separate tokens for each atom, so need to pull out Calpha atom as token
        # Skip ligands
        if "pae" in data:
            pae_matrix_full = np.array(data["pae"])
        else:
            print(f"no PAE data in {label} json file; quitting")
            sys.exit()

        # Set pae_matrix from subset of full PAE matrix from json file
        chosen_mask = token_mask
        if (
            rf3
            and len(token_mask) != pae_matrix_full.shape[0]
            and len(token_mask_covale) == pae_matrix_full.shape[0]
        ):
            chosen_mask = token_mask_covale
        token_array = np.array(chosen_mask)
        pae_matrix = pae_matrix_full[
            np.ix_(token_array.astype(bool), token_array.astype(bool))
        ]

        # Model ipTM from the summary_confidences file. AF3 provides a per-chain-pair
        # matrix; RF3's ComputeIPTM scores all interchain token pairs at once, so it
        # only writes one interface-wide scalar, applied to every pair as for AF2.
        iptm_af3 = init_chainpairdict_zeros(unique_chains)
        iptm_rf3 = -1.0
        summary_file_path = (
            openfold3_aggregated_path(pae_file_path) if of3 else summary_confidences_path(pae_file_path)
        )

        if summary_file_path is not None and os.path.exists(summary_file_path):
            with open(summary_file_path, "r") as file:
                data_summary = json.load(file)
            if of3:
                iptm_af3 = openfold3_chain_pair_iptm(data_summary, unique_chains)
            elif rf3:
                iptm_value = data_summary.get("iptm")
                iptm_rf3 = float(iptm_value) if iptm_value is not None else -1.0
            else:
                af3_chain_pair_iptm_data = data_summary.get("chain_pair_iptm")
                if af3_chain_pair_iptm_data is None:
                    print(
                        "Warning: AF3 summary has no chain_pair_iptm; "
                        "ipTM from summary will be 0",
                        file=sys.stderr,
                    )
                else:
                    for chain1 in unique_chains:
                        nchain1 = ord(chain1) - ord("A")  # map A,B,C... to 0,1,2...
                        for chain2 in unique_chains:
                            if chain1 == chain2:
                                continue
                            nchain2 = ord(chain2) - ord("A")
                            if nchain1 < len(
                                af3_chain_pair_iptm_data
                            ) and nchain2 < len(af3_chain_pair_iptm_data[nchain1]):
                                iptm_af3[chain1][chain2] = af3_chain_pair_iptm_data[
                                    nchain1
                                ][nchain2]
        else:
            print(f"{label} summary file does not exist: ", summary_file_path)

    # Compute chain-pair-specific interchain PTM and PAE, count valid pairs, and count unique residues
    # First, create dictionaries of appropriate size: top keys are chain1 and chain2 where chain1 != chain2
    # Nomenclature:
    # iptm_d0chn =  calculate iptm  from PAEs with no PAE cutoff; d0 = numres in chain pair = len(chain1) + len(chain2)
    # ipsae_d0chn = calculate ipsae from PAEs with PAE cutoff;    d0 = numres in chain pair = len(chain1) + len(chain2)
    # ipsae_d0dom = calculate ipsae from PAEs with PAE cutoff;    d0 from number of residues in chain1 and chain2 that have interchain PAE<cutoff
    # ipsae_d0res = calculate ipsae from PAEs with PAE cutoff;    d0 from number of residues in chain2 that have interchain PAE<cutoff given residue in chain1
    #
    # for each chain_pair iptm/ipsae, there is (for example)
    # ipsae_d0res_byres = by-residue array;
    # ipsae_d0res_asym  = asymmetric pair value (A->B is different from B->A)
    # ipsae_d0res_max   = maximum of A->B and B->A value
    # ipsae_d0res_asymres = identify of residue that provides each asym maximum
    # ipsae_d0res_maxres =  identify of residue that provides each maximum over both chains
    #
    # n0num = number of residues in whole complex provided by AF2 model
    # n0chn = number of residues in chain pair = len(chain1) + len(chain2)
    # n0dom = number of residues in chain pair that have good PAE values (<cutoff)
    # n0res = number of residues in chain2 that have good PAE residues for each residue of chain1

    iptm_d0chn_byres = init_chainpairdict_npzeros(unique_chains, numres)
    ipsae_d0chn_byres = init_chainpairdict_npzeros(unique_chains, numres)
    ipsae_d0dom_byres = init_chainpairdict_npzeros(unique_chains, numres)
    ipsae_d0res_byres = init_chainpairdict_npzeros(unique_chains, numres)

    iptm_d0chn_asym = init_chainpairdict_zeros(unique_chains)
    ipsae_d0chn_asym = init_chainpairdict_zeros(unique_chains)
    ipsae_d0dom_asym = init_chainpairdict_zeros(unique_chains)
    ipsae_d0res_asym = init_chainpairdict_zeros(unique_chains)

    iptm_d0chn_max = init_chainpairdict_zeros(unique_chains)
    ipsae_d0chn_max = init_chainpairdict_zeros(unique_chains)
    ipsae_d0dom_max = init_chainpairdict_zeros(unique_chains)
    ipsae_d0res_max = init_chainpairdict_zeros(unique_chains)

    iptm_d0chn_min = init_chainpairdict_zeros(unique_chains)
    ipsae_d0chn_min = init_chainpairdict_zeros(unique_chains)
    ipsae_d0dom_min = init_chainpairdict_zeros(unique_chains)
    ipsae_d0res_min = init_chainpairdict_zeros(unique_chains)

    iptm_d0chn_asymres = init_chainpairdict_zeros(unique_chains)
    ipsae_d0chn_asymres = init_chainpairdict_zeros(unique_chains)
    ipsae_d0dom_asymres = init_chainpairdict_zeros(unique_chains)
    ipsae_d0res_asymres = init_chainpairdict_zeros(unique_chains)

    iptm_d0chn_maxres = init_chainpairdict_zeros(unique_chains)
    ipsae_d0chn_maxres = init_chainpairdict_zeros(unique_chains)
    ipsae_d0dom_maxres = init_chainpairdict_zeros(unique_chains)
    ipsae_d0res_maxres = init_chainpairdict_zeros(unique_chains)

    iptm_d0chn_minres = init_chainpairdict_zeros(unique_chains)
    ipsae_d0chn_minres = init_chainpairdict_zeros(unique_chains)
    ipsae_d0dom_minres = init_chainpairdict_zeros(unique_chains)
    ipsae_d0res_minres = init_chainpairdict_zeros(unique_chains)

    n0chn = init_chainpairdict_zeros(unique_chains)
    n0dom = init_chainpairdict_zeros(unique_chains)
    n0dom_max = init_chainpairdict_zeros(unique_chains)
    n0dom_min = init_chainpairdict_zeros(unique_chains)
    n0res = init_chainpairdict_zeros(unique_chains)
    n0res_max = init_chainpairdict_zeros(unique_chains)
    n0res_min = init_chainpairdict_zeros(unique_chains)
    n0res_byres = init_chainpairdict_npzeros(unique_chains, numres)

    d0chn = init_chainpairdict_zeros(unique_chains)
    d0dom = init_chainpairdict_zeros(unique_chains)
    d0dom_max = init_chainpairdict_zeros(unique_chains)
    d0dom_min = init_chainpairdict_zeros(unique_chains)
    d0res = init_chainpairdict_zeros(unique_chains)
    d0res_max = init_chainpairdict_zeros(unique_chains)
    d0res_min = init_chainpairdict_zeros(unique_chains)
    d0res_byres = init_chainpairdict_npzeros(unique_chains, numres)

    valid_pair_counts = init_chainpairdict_zeros(unique_chains)
    dist_valid_pair_counts = init_chainpairdict_zeros(unique_chains)
    unique_residues_chain1 = init_chainpairdict_set(unique_chains)
    unique_residues_chain2 = init_chainpairdict_set(unique_chains)
    dist_unique_residues_chain1 = init_chainpairdict_set(unique_chains)
    dist_unique_residues_chain2 = init_chainpairdict_set(unique_chains)
    pDockQ_unique_residues = init_chainpairdict_set(unique_chains)

    pDockQ = init_chainpairdict_zeros(unique_chains)
    pDockQ2 = init_chainpairdict_zeros(unique_chains)
    LIS = init_chainpairdict_zeros(unique_chains)

    # pDockQ
    pDockQ_cutoff = 8.0

    for chain1 in unique_chains:
        for chain2 in unique_chains:
            if chain1 == chain2:
                continue
            npairs = 0
            for i in range(numres):
                if chains[i] != chain1:
                    continue
                valid_pairs = (chains == chain2) & (distances[i] <= pDockQ_cutoff)
                npairs += np.sum(valid_pairs)
                if valid_pairs.any():
                    pDockQ_unique_residues[chain1][chain2].add(i)
                    chain2residues = np.where(valid_pairs)[0]

                    for residue in chain2residues:
                        pDockQ_unique_residues[chain1][chain2].add(residue)

            if npairs > 0:
                nres = len(list(pDockQ_unique_residues[chain1][chain2]))
                mean_plddt = cb_plddt[
                    list(pDockQ_unique_residues[chain1][chain2])
                ].mean()
                x = mean_plddt * math.log10(npairs)
                pDockQ[chain1][chain2] = (
                    0.724 / (1 + math.exp(-0.052 * (x - 152.611))) + 0.018
                )
            else:
                mean_plddt = 0.0
                x = 0.0
                pDockQ[chain1][chain2] = 0.0
                nres = 0

    # pDockQ2

    for chain1 in unique_chains:
        for chain2 in unique_chains:
            if chain1 == chain2:
                continue
            npairs = 0
            sum_ptm = 0.0
            for i in range(numres):
                if chains[i] != chain1:
                    continue
                valid_pairs = (chains == chain2) & (distances[i] <= pDockQ_cutoff)
                if valid_pairs.any():
                    npairs += np.sum(valid_pairs)
                    pae_list = pae_matrix[i][valid_pairs]
                    pae_list_ptm = ptm_func_vec(pae_list, 10.0)
                    sum_ptm += pae_list_ptm.sum()

            if npairs > 0:
                nres = len(list(pDockQ_unique_residues[chain1][chain2]))
                mean_plddt = cb_plddt[
                    list(pDockQ_unique_residues[chain1][chain2])
                ].mean()
                mean_ptm = sum_ptm / npairs
                x = mean_plddt * mean_ptm
                pDockQ2[chain1][chain2] = (
                    1.31 / (1 + math.exp(-0.075 * (x - 84.733))) + 0.005
                )
            else:
                mean_plddt = 0.0
                x = 0.0
                nres = 0
                pDockQ2[chain1][chain2] = 0.0

    # LIS

    for chain1 in unique_chains:
        for chain2 in unique_chains:
            if chain1 == chain2:
                continue

            mask = (chains[:, None] == chain1) & (
                chains[None, :] == chain2
            )  # Select residues for (chain1, chain2)
            selected_pae = pae_matrix[mask]  # Get PAE values for this pair

            if selected_pae.size > 0:  # Ensure we have values
                valid_pae = selected_pae[selected_pae <= 12]  # Apply the threshold
                if valid_pae.size > 0:
                    scores = (12 - valid_pae) / 12  # Compute scores
                    avg_score = np.mean(scores)  # Average score for (chain1, chain2)
                    LIS[chain1][chain2] = avg_score
                else:
                    LIS[chain1][chain2] = 0.0  # No valid values
            else:
                LIS[chain1][chain2] = 0.0

    # calculate ipTM/ipSAE with and without PAE cutoff

    for chain1 in unique_chains:
        for chain2 in unique_chains:
            if chain1 == chain2:
                continue

            n0chn[chain1][chain2] = np.sum(chains == chain1) + np.sum(
                chains == chain2
            )  # total number of residues in chain1 and chain2
            d0chn[chain1][chain2] = calc_d0(
                n0chn[chain1][chain2], chain_pair_type[chain1][chain2]
            )
            ptm_matrix_d0chn = np.zeros((numres, numres))
            ptm_matrix_d0chn = ptm_func_vec(pae_matrix, d0chn[chain1][chain2])

            valid_pairs_iptm = chains == chain2
            valid_pairs_matrix = (chains == chain2) & (pae_matrix < pae_cutoff)

            for i in range(numres):

                if chains[i] != chain1:
                    continue

                valid_pairs_ipsae = valid_pairs_matrix[i]  # row for residue i of chain1
                iptm_d0chn_byres[chain1][chain2][i] = (
                    ptm_matrix_d0chn[i, valid_pairs_iptm].mean()
                    if valid_pairs_iptm.any()
                    else 0.0
                )
                ipsae_d0chn_byres[chain1][chain2][i] = (
                    ptm_matrix_d0chn[i, valid_pairs_ipsae].mean()
                    if valid_pairs_ipsae.any()
                    else 0.0
                )

                # Track unique residues contributing to the IPSAE for chain1,chain2
                valid_pair_counts[chain1][chain2] += np.sum(valid_pairs_ipsae)
                if valid_pairs_ipsae.any():
                    iresnum = residues[i]["resnum"]
                    unique_residues_chain1[chain1][chain2].add(iresnum)
                    for j in np.where(valid_pairs_ipsae)[0]:
                        jresnum = residues[j]["resnum"]
                        unique_residues_chain2[chain1][chain2].add(jresnum)

                # Track unique residues contributing to iptm in interface
                valid_pairs = (
                    (chains == chain2)
                    & (pae_matrix[i] < pae_cutoff)
                    & (distances[i] < dist_cutoff)
                )
                dist_valid_pair_counts[chain1][chain2] += np.sum(valid_pairs)

                # Track unique residues contributing to the IPTM
                if valid_pairs.any():
                    iresnum = residues[i]["resnum"]
                    dist_unique_residues_chain1[chain1][chain2].add(iresnum)
                    for j in np.where(valid_pairs)[0]:
                        jresnum = residues[j]["resnum"]
                        dist_unique_residues_chain2[chain1][chain2].add(jresnum)

    OUT2.write(
        "\t".join(
            [
                "i",
                "AlignChn",
                "ScoredChain",
                "AlignResNum",
                "AlignResType",
                "AlignRespLDDT",
                "n0chn",
                "n0dom",
                "n0res",
                "d0chn",
                "d0dom",
                "d0res",
                "ipTM_pae",
                "ipSAE_d0chn",
                "ipSAE_d0dom",
                "ipSAE",
            ]
        )
        + "\n"
    )
    for chain1 in unique_chains:
        for chain2 in unique_chains:
            if chain1 == chain2:
                continue
            residues_1 = len(unique_residues_chain1[chain1][chain2])
            residues_2 = len(unique_residues_chain2[chain1][chain2])
            n0dom[chain1][chain2] = residues_1 + residues_2
            d0dom[chain1][chain2] = calc_d0(
                n0dom[chain1][chain2], chain_pair_type[chain1][chain2]
            )

            ptm_matrix_d0dom = np.zeros((numres, numres))
            ptm_matrix_d0dom = ptm_func_vec(pae_matrix, d0dom[chain1][chain2])

            valid_pairs_matrix = (chains == chain2) & (pae_matrix < pae_cutoff)

            # Assuming valid_pairs_matrix is already defined
            n0res_byres_all = np.sum(valid_pairs_matrix, axis=1)
            d0res_byres_all = calc_d0_array(
                n0res_byres_all, chain_pair_type[chain1][chain2]
            )

            n0res_byres[chain1][chain2] = n0res_byres_all
            d0res_byres[chain1][chain2] = d0res_byres_all

            for i in range(numres):
                if chains[i] != chain1:
                    continue
                valid_pairs = valid_pairs_matrix[i]
                ipsae_d0dom_byres[chain1][chain2][i] = (
                    ptm_matrix_d0dom[i, valid_pairs].mean()
                    if valid_pairs.any()
                    else 0.0
                )

                ptm_row_d0res = np.zeros((numres))
                ptm_row_d0res = ptm_func_vec(
                    pae_matrix[i], d0res_byres[chain1][chain2][i]
                )
                ipsae_d0res_byres[chain1][chain2][i] = (
                    ptm_row_d0res[valid_pairs].mean() if valid_pairs.any() else 0.0
                )

                out_fields = [
                    str(i + 1),
                    str(chain1),
                    str(chain2),
                    str(residues[i]["resnum"]),
                    str(residues[i]["res"]),
                    f"{plddt[i]:.2f}",
                    str(int(n0chn[chain1][chain2])),
                    str(int(n0dom[chain1][chain2])),
                    str(int(n0res_byres[chain1][chain2][i])),
                    f"{d0chn[chain1][chain2]:.3f}",
                    f"{d0dom[chain1][chain2]:.3f}",
                    f"{d0res_byres[chain1][chain2][i]:.3f}",
                    f"{iptm_d0chn_byres[chain1][chain2][i]:.4f}",
                    f"{ipsae_d0chn_byres[chain1][chain2][i]:.4f}",
                    f"{ipsae_d0dom_byres[chain1][chain2][i]:.4f}",
                    f"{ipsae_d0res_byres[chain1][chain2][i]:.4f}",
                ]
                outstring = "\t".join(out_fields) + "\n"
                OUT2.write(outstring)

    # Compute interchain ipTM and ipSAE for each chain pair
    for chain1 in unique_chains:
        for chain2 in unique_chains:
            if chain1 == chain2:
                continue

            interchain_values = iptm_d0chn_byres[chain1][chain2]
            max_index = np.argmax(interchain_values)
            iptm_d0chn_asym[chain1][chain2] = interchain_values[max_index]
            iptm_d0chn_asymres[chain1][chain2] = (
                residues[max_index]["residue"] if max_index is not None else "None"
            )

            interchain_values = ipsae_d0chn_byres[chain1][chain2]
            max_index = np.argmax(interchain_values)
            ipsae_d0chn_asym[chain1][chain2] = interchain_values[max_index]
            ipsae_d0chn_asymres[chain1][chain2] = (
                residues[max_index]["residue"] if max_index is not None else "None"
            )

            interchain_values = ipsae_d0dom_byres[chain1][chain2]
            max_index = np.argmax(interchain_values)
            ipsae_d0dom_asym[chain1][chain2] = interchain_values[max_index]
            ipsae_d0dom_asymres[chain1][chain2] = (
                residues[max_index]["residue"] if max_index is not None else "None"
            )

            interchain_values = ipsae_d0res_byres[chain1][chain2]
            max_index = np.argmax(interchain_values)
            ipsae_d0res_asym[chain1][chain2] = interchain_values[max_index]
            ipsae_d0res_asymres[chain1][chain2] = (
                residues[max_index]["residue"] if max_index is not None else "None"
            )
            n0res[chain1][chain2] = n0res_byres[chain1][chain2][max_index]
            d0res[chain1][chain2] = d0res_byres[chain1][chain2][max_index]

            # pick maximum value for each chain pair for each iptm/ipsae type
            if chain1 > chain2:
                maxvalue = max(
                    iptm_d0chn_asym[chain1][chain2], iptm_d0chn_asym[chain2][chain1]
                )
                if maxvalue == iptm_d0chn_asym[chain1][chain2]:
                    maxres = iptm_d0chn_asymres[chain1][chain2]
                else:
                    maxres = iptm_d0chn_asymres[chain2][chain1]
                iptm_d0chn_max[chain1][chain2] = maxvalue
                iptm_d0chn_maxres[chain1][chain2] = maxres
                iptm_d0chn_max[chain2][chain1] = maxvalue
                iptm_d0chn_maxres[chain2][chain1] = maxres

                minvalue = min(
                    iptm_d0chn_asym[chain1][chain2], iptm_d0chn_asym[chain2][chain1]
                )
                if minvalue == iptm_d0chn_asym[chain1][chain2]:
                    minres = iptm_d0chn_asymres[chain1][chain2]
                else:
                    minres = iptm_d0chn_asymres[chain2][chain1]
                iptm_d0chn_min[chain1][chain2] = minvalue
                iptm_d0chn_minres[chain1][chain2] = minres
                iptm_d0chn_min[chain2][chain1] = minvalue
                iptm_d0chn_minres[chain2][chain1] = minres

                maxvalue = max(
                    ipsae_d0chn_asym[chain1][chain2], ipsae_d0chn_asym[chain2][chain1]
                )
                if maxvalue == ipsae_d0chn_asym[chain1][chain2]:
                    maxres = ipsae_d0chn_asymres[chain1][chain2]
                else:
                    maxres = ipsae_d0chn_asymres[chain2][chain1]
                ipsae_d0chn_max[chain1][chain2] = maxvalue
                ipsae_d0chn_maxres[chain1][chain2] = maxres
                ipsae_d0chn_max[chain2][chain1] = maxvalue
                ipsae_d0chn_maxres[chain2][chain1] = maxres

                minvalue = min(
                    ipsae_d0chn_asym[chain1][chain2], ipsae_d0chn_asym[chain2][chain1]
                )
                if minvalue == ipsae_d0chn_asym[chain1][chain2]:
                    minres = ipsae_d0chn_asymres[chain1][chain2]
                else:
                    minres = ipsae_d0chn_asymres[chain2][chain1]
                ipsae_d0chn_min[chain1][chain2] = minvalue
                ipsae_d0chn_minres[chain1][chain2] = minres
                ipsae_d0chn_min[chain2][chain1] = minvalue
                ipsae_d0chn_minres[chain2][chain1] = minres

                maxvalue = max(
                    ipsae_d0dom_asym[chain1][chain2], ipsae_d0dom_asym[chain2][chain1]
                )
                if maxvalue == ipsae_d0dom_asym[chain1][chain2]:
                    maxres = ipsae_d0dom_asymres[chain1][chain2]
                    maxn0 = n0dom[chain1][chain2]
                    maxd0 = d0dom[chain1][chain2]
                else:
                    maxres = ipsae_d0dom_asymres[chain2][chain1]
                    maxn0 = n0dom[chain2][chain1]
                    maxd0 = d0dom[chain2][chain1]
                ipsae_d0dom_max[chain1][chain2] = maxvalue
                ipsae_d0dom_maxres[chain1][chain2] = maxres
                ipsae_d0dom_max[chain2][chain1] = maxvalue
                ipsae_d0dom_maxres[chain2][chain1] = maxres
                n0dom_max[chain1][chain2] = maxn0
                n0dom_max[chain2][chain1] = maxn0
                d0dom_max[chain1][chain2] = maxd0
                d0dom_max[chain2][chain1] = maxd0

                minvalue = min(
                    ipsae_d0dom_asym[chain1][chain2], ipsae_d0dom_asym[chain2][chain1]
                )
                if minvalue == ipsae_d0dom_asym[chain1][chain2]:
                    minres = ipsae_d0dom_asymres[chain1][chain2]
                    minn0 = n0dom[chain1][chain2]
                    mind0 = d0dom[chain1][chain2]
                else:
                    minres = ipsae_d0dom_asymres[chain2][chain1]
                    minn0 = n0dom[chain2][chain1]
                    mind0 = d0dom[chain2][chain1]
                ipsae_d0dom_min[chain1][chain2] = minvalue
                ipsae_d0dom_minres[chain1][chain2] = minres
                ipsae_d0dom_min[chain2][chain1] = minvalue
                ipsae_d0dom_minres[chain2][chain1] = minres
                n0dom_min[chain1][chain2] = minn0
                n0dom_min[chain2][chain1] = minn0
                d0dom_min[chain1][chain2] = mind0
                d0dom_min[chain2][chain1] = mind0

                maxvalue = max(
                    ipsae_d0res_asym[chain1][chain2], ipsae_d0res_asym[chain2][chain1]
                )
                if maxvalue == ipsae_d0res_asym[chain1][chain2]:
                    maxres = ipsae_d0res_asymres[chain1][chain2]
                    maxn0 = n0res[chain1][chain2]
                    maxd0 = d0res[chain1][chain2]
                else:
                    maxres = ipsae_d0res_asymres[chain2][chain1]
                    maxn0 = n0res[chain2][chain1]
                    maxd0 = d0res[chain2][chain1]
                ipsae_d0res_max[chain1][chain2] = maxvalue
                ipsae_d0res_maxres[chain1][chain2] = maxres
                ipsae_d0res_max[chain2][chain1] = maxvalue
                ipsae_d0res_maxres[chain2][chain1] = maxres
                n0res_max[chain1][chain2] = maxn0
                n0res_max[chain2][chain1] = maxn0
                d0res_max[chain1][chain2] = maxd0
                d0res_max[chain2][chain1] = maxd0

                minvalue = min(
                    ipsae_d0res_asym[chain1][chain2], ipsae_d0res_asym[chain2][chain1]
                )
                if minvalue == ipsae_d0res_asym[chain1][chain2]:
                    minres = ipsae_d0res_asymres[chain1][chain2]
                    minn0 = n0res[chain1][chain2]
                    mind0 = d0res[chain1][chain2]
                else:
                    minres = ipsae_d0res_asymres[chain2][chain1]
                    minn0 = n0res[chain2][chain1]
                    mind0 = d0res[chain2][chain1]
                ipsae_d0res_min[chain1][chain2] = minvalue
                ipsae_d0res_minres[chain1][chain2] = minres
                ipsae_d0res_min[chain2][chain1] = minvalue
                ipsae_d0res_minres[chain2][chain1] = minres
                n0res_min[chain1][chain2] = minn0
                n0res_min[chain2][chain1] = minn0
                d0res_min[chain1][chain2] = mind0
                d0res_min[chain2][chain1] = mind0

    chaincolor = {
        "A": "magenta",
        "B": "marine",
        "C": "lime",
        "D": "orange",
        "E": "yellow",
        "F": "cyan",
        "G": "lightorange",
        "H": "pink",
        "I": "deepteal",
        "J": "forest",
        "K": "lightblue",
        "L": "slate",
        "M": "violet",
        "N": "arsenic",
        "O": "iodine",
        "P": "silver",
        "Q": "red",
        "R": "sulfur",
        "S": "purple",
        "T": "olive",
        "U": "palegreen",
        "V": "green",
        "W": "blue",
        "X": "palecyan",
        "Y": "limon",
        "Z": "chocolate",
    }

    chainpairs = set()
    for chain1 in unique_chains:
        for chain2 in unique_chains:
            if chain1 >= chain2:
                continue
            chainpairs.add(chain1 + "-" + chain2)

    OUT.write(
        "\n"
        + "\t".join(
            [
                "Chn1",
                "Chn2",
                "PAE",
                "Dist",
                "Type",
                "ipSAE",
                "ipSAE_d0chn",
                "ipSAE_d0dom",
                "ipTM_af",
                "ipTM_d0chn",
                "pDockQ",
                "pDockQ2",
                "LIS",
                "n0res",
                "n0chn",
                "n0dom",
                "d0res",
                "d0chn",
                "d0dom",
                "nres1",
                "nres2",
                "dist1",
                "dist2",
                "Model",
            ]
        )
        + "\n"
    )
    PML.write(
        "# "
        + "\t".join(
            [
                "Chn1",
                "Chn2",
                "PAE",
                "Dist",
                "Type",
                "ipSAE",
                "ipSAE_d0chn",
                "ipSAE_d0dom",
                "ipTM_af",
                "ipTM_d0chn",
                "pDockQ",
                "pDockQ2",
                "LIS",
                "n0res",
                "n0chn",
                "n0dom",
                "d0res",
                "d0chn",
                "d0dom",
                "nres1",
                "nres2",
                "dist1",
                "dist2",
                "Model",
            ]
        )
        + "\n"
    )
    for pair in sorted(chainpairs):
        (chain_a, chain_b) = pair.split("-")
        pair1 = (chain_a, chain_b)
        pair2 = (chain_b, chain_a)
        for pair in (pair1, pair2):
            chain1 = pair[0]
            chain2 = pair[1]

            if chain1 in chaincolor:
                color1 = chaincolor[chain1]
            else:
                color1 = "magenta"

            if chain2 in chaincolor:
                color2 = chaincolor[chain2]
            else:
                color2 = "marine"

            residues_1 = len(unique_residues_chain1[chain1][chain2])
            residues_2 = len(unique_residues_chain2[chain1][chain2])
            dist_residues_1 = len(dist_unique_residues_chain1[chain1][chain2])
            dist_residues_2 = len(dist_unique_residues_chain2[chain1][chain2])
            pairs = valid_pair_counts[chain1][chain2]
            dist_pairs = dist_valid_pair_counts[chain1][chain2]
            if af2:
                iptm_af = iptm_af2  # same for all chain pairs in entry
            if af3 or of3:
                iptm_af = iptm_af3[chain1][
                    chain2
                ]  # symmetric value for each chain pair
            if rf3:
                iptm_af = iptm_rf3  # same for all chain pairs in entry
            if boltz:
                iptm_af = iptm_boltz[chain1][chain2]

            out_fields = [
                str(chain1),
                str(chain2),
                str(pae_string),
                str(dist_string),
                "asym",
                f"{ipsae_d0res_asym[chain1][chain2]:.6f}",
                f"{ipsae_d0chn_asym[chain1][chain2]:.6f}",
                f"{ipsae_d0dom_asym[chain1][chain2]:.6f}",
                f"{iptm_af:.3f}",
                f"{iptm_d0chn_asym[chain1][chain2]:.6f}",
                f"{pDockQ[chain1][chain2]:.4f}",
                f"{pDockQ2[chain1][chain2]:.4f}",
                f"{LIS[chain1][chain2]:.4f}",
                str(int(n0res[chain1][chain2])),
                str(int(n0chn[chain1][chain2])),
                str(int(n0dom[chain1][chain2])),
                f"{d0res[chain1][chain2]:.2f}",
                f"{d0chn[chain1][chain2]:.2f}",
                f"{d0dom[chain1][chain2]:.2f}",
                str(residues_1),
                str(residues_2),
                str(dist_residues_1),
                str(dist_residues_2),
                str(pdb_stem),
            ]
            outstring = "\t".join(out_fields) + "\n"
            OUT.write(outstring)
            PML.write("# " + outstring)
            if chain1 > chain2:
                residues_1 = max(
                    len(unique_residues_chain2[chain1][chain2]),
                    len(unique_residues_chain1[chain2][chain1]),
                )
                residues_2 = max(
                    len(unique_residues_chain1[chain1][chain2]),
                    len(unique_residues_chain2[chain2][chain1]),
                )
                dist_residues_1 = max(
                    len(dist_unique_residues_chain2[chain1][chain2]),
                    len(dist_unique_residues_chain1[chain2][chain1]),
                )
                dist_residues_2 = max(
                    len(dist_unique_residues_chain1[chain1][chain2]),
                    len(dist_unique_residues_chain2[chain2][chain1]),
                )

                iptm_af_value = iptm_af
                pDockQ2_value = max(pDockQ2[chain1][chain2], pDockQ2[chain2][chain1])
                if boltz:
                    iptm_af_value = max(
                        iptm_boltz[chain1][chain2], iptm_boltz[chain2][chain1]
                    )

                LIS_Score = (LIS[chain1][chain2] + LIS[chain2][chain1]) / 2.0
                out_fields = [
                    str(chain2),
                    str(chain1),
                    str(pae_string),
                    str(dist_string),
                    "max",
                    f"{ipsae_d0res_max[chain1][chain2]:.6f}",
                    f"{ipsae_d0chn_max[chain1][chain2]:.6f}",
                    f"{ipsae_d0dom_max[chain1][chain2]:.6f}",
                    f"{iptm_af_value:.3f}",
                    f"{iptm_d0chn_max[chain1][chain2]:.6f}",
                    f"{pDockQ[chain1][chain2]:.4f}",
                    f"{pDockQ2_value:.4f}",
                    f"{LIS_Score:.4f}",
                    str(int(n0res_max[chain1][chain2])),
                    str(int(n0chn[chain1][chain2])),
                    str(int(n0dom_max[chain1][chain2])),
                    f"{d0res_max[chain1][chain2]:.2f}",
                    f"{d0chn[chain1][chain2]:.2f}",
                    f"{d0dom_max[chain1][chain2]:.2f}",
                    str(residues_1),
                    str(residues_2),
                    str(dist_residues_1),
                    str(dist_residues_2),
                    str(pdb_stem),
                ]
                outstring = "\t".join(out_fields) + "\n"
                OUT.write(outstring)
                PML.write("# " + outstring)

                residues_1_min = min(
                    len(unique_residues_chain2[chain1][chain2]),
                    len(unique_residues_chain1[chain2][chain1]),
                )
                residues_2_min = min(
                    len(unique_residues_chain1[chain1][chain2]),
                    len(unique_residues_chain2[chain2][chain1]),
                )
                dist_residues_1_min = min(
                    len(dist_unique_residues_chain2[chain1][chain2]),
                    len(dist_unique_residues_chain1[chain2][chain1]),
                )
                dist_residues_2_min = min(
                    len(dist_unique_residues_chain1[chain1][chain2]),
                    len(dist_unique_residues_chain2[chain2][chain1]),
                )

                iptm_af_value_min = iptm_af
                pDockQ2_value_min = min(pDockQ2[chain1][chain2], pDockQ2[chain2][chain1])
                if boltz:
                    iptm_af_value_min = min(
                        iptm_boltz[chain1][chain2], iptm_boltz[chain2][chain1]
                    )

                LIS_Score_min = (LIS[chain1][chain2] + LIS[chain2][chain1]) / 2.0

                out_fields_min = [
                    str(chain2),
                    str(chain1),
                    str(pae_string),
                    str(dist_string),
                    "min",
                    f"{ipsae_d0res_min[chain1][chain2]:.6f}",
                    f"{ipsae_d0chn_min[chain1][chain2]:.6f}",
                    f"{ipsae_d0dom_min[chain1][chain2]:.6f}",
                    f"{iptm_af_value_min:.3f}",
                    f"{iptm_d0chn_min[chain1][chain2]:.6f}",
                    f"{pDockQ[chain1][chain2]:.4f}",
                    f"{pDockQ2_value_min:.4f}",
                    f"{LIS_Score_min:.4f}",
                    str(int(n0res_min[chain1][chain2])),
                    str(int(n0chn[chain1][chain2])),
                    str(int(n0dom_min[chain1][chain2])),
                    f"{d0res_min[chain1][chain2]:.2f}",
                    f"{d0chn[chain1][chain2]:.2f}",
                    f"{d0dom_min[chain1][chain2]:.2f}",
                    str(residues_1_min),
                    str(residues_2_min),
                    str(dist_residues_1_min),
                    str(dist_residues_2_min),
                    str(pdb_stem),
                ]
                outstring_min = "\t".join(out_fields_min) + "\n"
                OUT.write(outstring_min)
                PML.write("# " + outstring_min)

            chain_pair = f"color_{chain1}_{chain2}"
            chain1_residues = f"chain  {chain1} and resi {contiguous_ranges(unique_residues_chain1[chain1][chain2])}"
            chain2_residues = f"chain  {chain2} and resi {contiguous_ranges(unique_residues_chain2[chain1][chain2])}"
            PML.write(
                f"alias {chain_pair}, color gray80, all; color {color1}, {chain1_residues}; color {color2}, {chain2_residues}\n\n"
            )
        OUT.write("\n")

    OUT.close()
    PML.close()
    OUT2.close()

    if getattr(args, "update_summary", None) and (af3 or rf3 or boltz or of3):
        summary_path = args.update_summary
        binder_chain = getattr(args, "binder_chain", "A")
        target_chain = getattr(args, "target_chain", "B")
        ipsae_binder_target = None
        ipsae_target_binder = None
        ipsae_min = None
        
        prefix = ""
        if rf3:
            prefix = "rf3_"
            
        binder_chains = [c.strip() for c in str(binder_chain).split(",") if c.strip() and c.strip() in unique_chains]
        target_chains = [c.strip() for c in str(target_chain).split(",") if c.strip() and c.strip() in unique_chains]
        bt_vals, tb_vals, min_vals = [], [], []
        for b in binder_chains:
            for t in target_chains:
                if b == t:
                    continue
                bt_vals.append(float(ipsae_d0res_asym[b][t]))
                tb_vals.append(float(ipsae_d0res_asym[t][b]))
                ch_lo, ch_hi = (min(b, t), max(b, t))
                min_vals.append(float(ipsae_d0res_min[ch_hi][ch_lo]))
        if min_vals:
            ipsae_binder_target = max(bt_vals)
            ipsae_target_binder = max(tb_vals)
            ipsae_min = max(min_vals)
        if os.path.exists(summary_path):
            with open(summary_path, "r") as f:
                summary_data = json.load(f)
            summary_data[f"{prefix}ipsae_binder_target"] = ipsae_binder_target
            summary_data[f"{prefix}ipsae_target_binder"] = ipsae_target_binder
            summary_data[f"{prefix}ipsae_min"] = ipsae_min
            with open(summary_path, "w") as f:
                json.dump(summary_data, f, indent=2)
        else:
            print(
                f"Warning: --update-summary path does not exist: {summary_path}",
                file=sys.stderr,
            )


if __name__ == "__main__":
    main()
