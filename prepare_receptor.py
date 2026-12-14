#!/usr/bin/env python3

"""
prepare_receptor.py

Prepare receptor for AutoDock Vina virtual screening.
- Downloads from RCSB PDB or loads a local PDB file.
- Filters protein chains and removes waters/heteroatoms (retaining catalytic metals).
- Builds explicit 3D polar hydrogens (HD) for backbone amides and polar/charged side chains.
- Assigns partial charges (Kollman or united-atom Gasteiger) and AutoDock atom types.
- Audits polar hydrogen counts and net charge, and generates conf.txt and receptor_info.json.

Output:
    receptor_docking/
        receptor_original.pdb
        receptor_cleaned.pdb
        receptor.pdbqt
        conf.txt
        receptor_info.json
"""

import json
import shutil

from pathlib import Path
import numpy as np
import requests
from Bio.PDB import PDBIO, PDBParser, Select
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

# ==========================================================
# CONSTANTS & CHARGE TABLES
# ==========================================================

RECEPTOR_METAL_IONS = {"ZN", "MG", "MN", "CA", "FE", "FE2", "CU", "CO", "NI"}

AROMATIC_RESIDUE_ATOMS = {
    ("PHE", "CG"), ("PHE", "CD1"), ("PHE", "CD2"), ("PHE", "CE1"), ("PHE", "CE2"), ("PHE", "CZ"),
    ("TYR", "CG"), ("TYR", "CD1"), ("TYR", "CD2"), ("TYR", "CE1"), ("TYR", "CE2"), ("TYR", "CZ"),
    ("TRP", "CG"), ("TRP", "CD1"), ("TRP", "CD2"), ("TRP", "CE2"), ("TRP", "CE3"), ("TRP", "CZ2"), ("TRP", "CZ3"), ("TRP", "CH2"),
    ("HIS", "CG"), ("HIS", "CD2"), ("HIS", "CE1"),
}

# Standard united-atom Kollman partial charges
KOLLMAN_CHARGES = {
    ("BACKBONE", "N"): -0.463, ("BACKBONE", "HN"): 0.252, ("BACKBONE", "H"): 0.252,
    ("BACKBONE", "CA"): 0.035, ("BACKBONE", "C"): 0.616, ("BACKBONE", "O"): -0.504,
    ("PRO", "N"): -0.254, ("PRO", "CA"): 0.015, ("PRO", "CB"): 0.018, ("PRO", "CG"): 0.012, ("PRO", "CD"): 0.025,
    ("ALA", "CB"): -0.098,
    ("VAL", "CB"): -0.012, ("VAL", "CG1"): -0.085, ("VAL", "CG2"): -0.085,
    ("LEU", "CB"): -0.052, ("LEU", "CG"): -0.015, ("LEU", "CD1"): -0.085, ("LEU", "CD2"): -0.085,
    ("ILE", "CB"): -0.012, ("ILE", "CG1"): -0.052, ("ILE", "CG2"): -0.085, ("ILE", "CD1"): -0.085,
    ("MET", "CB"): -0.035, ("MET", "CG"): 0.042, ("MET", "SD"): -0.273, ("MET", "CE"): 0.056,
    ("PHE", "CB"): -0.032, ("PHE", "CG"): -0.002, ("PHE", "CD1"): -0.002, ("PHE", "CD2"): -0.002,
    ("PHE", "CE1"): -0.002, ("PHE", "CE2"): -0.002, ("PHE", "CZ"): -0.002,
    ("SER", "CB"): 0.145, ("SER", "OG"): -0.550, ("SER", "HG"): 0.317,
    ("THR", "CB"): 0.165, ("THR", "OG1"): -0.556, ("THR", "HG1"): 0.310, ("THR", "CG2"): -0.068,
    ("TYR", "CB"): -0.032, ("TYR", "CG"): -0.002, ("TYR", "CD1"): -0.002, ("TYR", "CD2"): -0.002,
    ("TYR", "CE1"): -0.035, ("TYR", "CE2"): -0.035, ("TYR", "CZ"): 0.235, ("TYR", "OH"): -0.532, ("TYR", "HH"): 0.326,
    ("CYS", "CB"): 0.048, ("CYS", "SG"): -0.335, ("CYS", "HG"): 0.199,
    ("TRP", "CB"): -0.032, ("TRP", "CG"): -0.025, ("TRP", "CD1"): 0.052, ("TRP", "CD2"): 0.015,
    ("TRP", "NE1"): -0.365, ("TRP", "HE1"): 0.275, ("TRP", "CE2"): 0.065, ("TRP", "CE3"): -0.015,
    ("TRP", "CZ2"): -0.015, ("TRP", "CZ3"): -0.015, ("TRP", "CH2"): -0.015,
    ("HIS", "CB"): 0.018, ("HIS", "CG"): 0.065, ("HIS", "ND1"): -0.382, ("HIS", "HD1"): 0.268,
    ("HIS", "CD2"): 0.045, ("HIS", "CE1"): 0.145, ("HIS", "NE2"): -0.242, ("HIS", "HE2"): 0.245,
    ("ASN", "CB"): -0.028, ("ASN", "CG"): 0.568, ("ASN", "OD1"): -0.472,
    ("ASN", "ND2"): -0.688, ("ASN", "HD21"): 0.266, ("ASN", "HD22"): 0.266,
    ("GLN", "CB"): -0.035, ("GLN", "CG"): -0.028, ("GLN", "CD"): 0.568, ("GLN", "OE1"): -0.472,
    ("GLN", "NE2"): -0.688, ("GLN", "HE21"): 0.266, ("GLN", "HE22"): 0.266,
    ("ASP", "CB"): -0.095, ("ASP", "CG"): 0.650, ("ASP", "OD1"): -0.821, ("ASP", "OD2"): -0.821,
    ("GLU", "CB"): -0.035, ("GLU", "CG"): -0.095, ("GLU", "CD"): 0.650, ("GLU", "OE1"): -0.821, ("GLU", "OE2"): -0.821,
    ("LYS", "CB"): -0.025, ("LYS", "CG"): -0.015, ("LYS", "CD"): 0.012, ("LYS", "CE"): 0.218,
    ("LYS", "NZ"): -0.272, ("LYS", "HZ1"): 0.331, ("LYS", "HZ2"): 0.331, ("LYS", "HZ3"): 0.331,
    ("ARG", "CB"): -0.025, ("ARG", "CG"): -0.015, ("ARG", "CD"): 0.145,
    ("ARG", "NE"): -0.415, ("ARG", "HE"): 0.275, ("ARG", "CZ"): 0.648,
    ("ARG", "NH1"): -0.585, ("ARG", "HH11"): 0.342, ("ARG", "HH12"): 0.342,
    ("ARG", "NH2"): -0.585, ("ARG", "HH21"): 0.342, ("ARG", "HH22"): 0.342,
    ("ZN", "ZN"): 2.000, ("MG", "MG"): 2.000, ("CA", "CA"): 2.000,
    ("MN", "MN"): 2.000, ("FE", "FE"): 2.000, ("FE2", "FE"): 2.000, ("CU", "CU"): 2.000,
}


def build_gasteiger_residue_table() -> dict[tuple[str, str], float]:
    """Compute united-atom Gasteiger-Marsili partial charges for standard amino acids via RDKit."""
    capped_templates = {
        "GLY": ("CC(=O)NCC(=O)NC", ["N", "CA", "C", "O"]),
        "ALA": ("CC(=O)NC(C)C(=O)NC", ["N", "CA", "CB", "C", "O"]),
        "VAL": ("CC(=O)NC(C(C)C)C(=O)NC", ["N", "CA", "CB", "CG1", "CG2", "C", "O"]),
        "LEU": ("CC(=O)NC(CC(C)C)C(=O)NC", ["N", "CA", "CB", "CG", "CD1", "CD2", "C", "O"]),
        "ILE": ("CC(=O)NC(C(C)CC)C(=O)NC", ["N", "CA", "CB", "CG2", "CG1", "CD1", "C", "O"]),
        "PRO": ("CC(=O)N1CCCC1C(=O)NC", ["N", "CD", "CG", "CB", "CA", "C", "O"]),
        "PHE": ("CC(=O)NC(Cc1ccccc1)C(=O)NC", ["N", "CA", "CB", "CG", "CD1", "CE1", "CZ", "CE2", "CD2", "C", "O"]),
        "TYR": ("CC(=O)NC(Cc1ccc(O)cc1)C(=O)NC", ["N", "CA", "CB", "CG", "CD1", "CE1", "CZ", "OH", "CE2", "CD2", "C", "O"]),
        "TRP": ("CC(=O)NC(Cc1c[nH]c2ccccc12)C(=O)NC", ["N", "CA", "CB", "CG", "CD1", "NE1", "CE2", "CZ2", "CH2", "CZ3", "CE3", "CD2", "C", "O"]),
        "SER": ("CC(=O)NC(CO)C(=O)NC", ["N", "CA", "CB", "OG", "C", "O"]),
        "THR": ("CC(=O)NC(C(O)C)C(=O)NC", ["N", "CA", "CB", "OG1", "CG2", "C", "O"]),
        "CYS": ("CC(=O)NC(CS)C(=O)NC", ["N", "CA", "CB", "SG", "C", "O"]),
        "MET": ("CC(=O)NC(CCSC)C(=O)NC", ["N", "CA", "CB", "CG", "SD", "CE", "C", "O"]),
        "ASN": ("CC(=O)NC(CC(=O)N)C(=O)NC", ["N", "CA", "CB", "CG", "OD1", "ND2", "C", "O"]),
        "GLN": ("CC(=O)NC(CCC(=O)N)C(=O)NC", ["N", "CA", "CB", "CG", "CD", "OE1", "NE2", "C", "O"]),
        "ASP": ("CC(=O)NC(CC(=O)[O-])C(=O)NC", ["N", "CA", "CB", "CG", "OD1", "OD2", "C", "O"]),
        "GLU": ("CC(=O)NC(CCC(=O)[O-])C(=O)NC", ["N", "CA", "CB", "CG", "CD", "OE1", "OE2", "C", "O"]),
        "LYS": ("CC(=O)NC(CCCC[NH3+])C(=O)NC", ["N", "CA", "CB", "CG", "CD", "CE", "NZ", "C", "O"]),
        "ARG": ("CC(=O)NC(CCCNC(=[NH2+])N)C(=O)NC", ["N", "CA", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2", "C", "O"]),
        "HIS": ("CC(=O)NC(Cc1c[nH]cn1)C(=O)NC", ["N", "CA", "CB", "CG", "CD2", "NE2", "CE1", "ND1", "C", "O"]),
    }

    polar_h_map = {
        ("BACKBONE", "N"): ["HN"],
        ("SER", "OG"): ["HG"],
        ("THR", "OG1"): ["HG1"],
        ("TYR", "OH"): ["HH"],
        ("CYS", "SG"): ["HG"],
        ("TRP", "NE1"): ["HE1"],
        ("HIS", "ND1"): ["HD1"],
        ("HIS", "NE2"): ["HE2"],
        ("ASN", "ND2"): ["HD21", "HD22"],
        ("GLN", "NE2"): ["HE21", "HE22"],
        ("LYS", "NZ"): ["HZ1", "HZ2", "HZ3"],
        ("ARG", "NE"): ["HE"],
        ("ARG", "NH1"): ["HH11", "HH12"],
        ("ARG", "NH2"): ["HH21", "HH22"],
    }

    table: dict[tuple[str, str], float] = {
        ("ZN", "ZN"): 2.000, ("MG", "MG"): 2.000, ("CA", "CA"): 2.000,
        ("MN", "MN"): 2.000, ("FE", "FE"): 2.000, ("FE2", "FE"): 2.000, ("CU", "CU"): 2.000,
    }
    backbone_samples: dict[str, list[float]] = {"N": [], "HN": [], "CA": [], "C": [], "O": []}

    for resname, (smiles, heavy_names) in capped_templates.items():
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        AllChem.ComputeGasteigerCharges(mol)
        n_heavy = mol.GetNumHeavyAtoms()
        core_indices = list(range(3, n_heavy - 2))
        if len(core_indices) != len(heavy_names):
            continue

        for idx_atom, aname in zip(core_indices, heavy_names):
            atom = mol.GetAtomWithIdx(idx_atom)
            q_heavy = float(atom.GetDoubleProp("_GasteigerCharge"))
            if np.isnan(q_heavy):
                q_heavy = 0.0

            h_neighbors = [nbr for nbr in atom.GetNeighbors() if nbr.GetAtomicNum() == 1]
            if atom.GetAtomicNum() == 6:
                for h_nbr in h_neighbors:
                    qh = float(h_nbr.GetDoubleProp("_GasteigerCharge"))
                    if not np.isnan(qh):
                        q_heavy += qh
                table[(resname, aname)] = round(q_heavy, 3)
            else:
                table[(resname, aname)] = round(q_heavy, 3)
                h_labels = (
                    polar_h_map.get(("BACKBONE", aname), [])
                    if aname == "N" and resname != "PRO"
                    else polar_h_map.get((resname, aname), [])
                )
                if h_neighbors and h_labels:
                    q_each_h = round(
                        float(np.mean([
                            float(h.GetDoubleProp("_GasteigerCharge"))
                            for h in h_neighbors
                            if not np.isnan(float(h.GetDoubleProp("_GasteigerCharge")))
                        ])),
                        3,
                    )
                    for h_lbl in h_labels:
                        table[(resname, h_lbl)] = q_each_h
                        if h_lbl == "HN":
                            backbone_samples["HN"].append(q_each_h)

            if aname in backbone_samples and resname != "PRO":
                backbone_samples[aname].append(table[(resname, aname)])

    for b_atom, vals in backbone_samples.items():
        if vals:
            table[("BACKBONE", b_atom)] = round(float(np.mean(vals)), 3)
    table[("BACKBONE", "H")] = table.get(("BACKBONE", "HN"), 0.165)
    return table


GASTEIGER_CHARGES = build_gasteiger_residue_table()


# ==========================================================
# SELECTOR & GEOMETRY HELPERS
# ==========================================================

class ChainReceptorSelector(Select):
    """Keeps selected chains, standard amino acids, and catalytic metal ions."""

    def __init__(self, allowed_chains: set[str] | None = None, keep_metals: bool = True):
        self.allowed_chains = allowed_chains
        self.keep_metals = keep_metals

    def accept_chain(self, chain):
        if self.allowed_chains is None:
            return True
        return chain.id in self.allowed_chains

    def accept_residue(self, residue):
        hetflag = residue.id[0]
        resname = residue.get_resname().strip().upper()
        if hetflag == " ":
            return True
        if self.keep_metals and resname in RECEPTOR_METAL_IONS:
            return True
        return False

    def accept_atom(self, atom):
        return atom.get_altloc() in (" ", "A", "1")


def _unit_vec(v: np.ndarray) -> np.ndarray:
    norm = float(np.linalg.norm(v))
    return v / norm if norm > 1e-8 else np.array([1.0, 0.0, 0.0], dtype=float)


def build_polar_hydrogens_for_residue(res, prev_c_coord: np.ndarray | None) -> list[tuple[str, np.ndarray]]:
    """Construct ideal 3D coordinates for polar hydrogens (HD) on backbone amides and polar side chains."""
    resname = res.get_resname().strip().upper()
    polar_hs: list[tuple[str, np.ndarray]] = []

    def get_xyz(aname: str) -> np.ndarray | None:
        return np.array(res[aname].get_coord(), dtype=float) if aname in res else None

    # 1. Backbone amide HN
    n_xyz = get_xyz("N")
    ca_xyz = get_xyz("CA")
    if resname != "PRO" and n_xyz is not None and ca_xyz is not None and prev_c_coord is not None:
        bisector = _unit_vec(_unit_vec(n_xyz - prev_c_coord) + _unit_vec(n_xyz - ca_xyz))
        polar_hs.append(("HN", n_xyz + 1.01 * bisector))

    # 2. Side-chain polar hydrogens
    if resname == "SER":
        og, cb, ca = get_xyz("OG"), get_xyz("CB"), get_xyz("CA")
        if og is not None and cb is not None:
            ref_dir = _unit_vec(cb - ca) if ca is not None else np.array([0.0, 0.0, 1.0])
            axis = _unit_vec(og - cb)
            perp = _unit_vec(ref_dir - np.dot(ref_dir, axis) * axis)
            h_dir = _unit_vec(np.cos(np.deg2rad(70.5)) * axis + np.sin(np.deg2rad(70.5)) * perp)
            polar_hs.append(("HG", og + 0.96 * h_dir))

    elif resname == "THR":
        og1, cb, ca = get_xyz("OG1"), get_xyz("CB"), get_xyz("CA")
        if og1 is not None and cb is not None:
            ref_dir = _unit_vec(cb - ca) if ca is not None else np.array([0.0, 0.0, 1.0])
            axis = _unit_vec(og1 - cb)
            perp = _unit_vec(ref_dir - np.dot(ref_dir, axis) * axis)
            h_dir = _unit_vec(np.cos(np.deg2rad(70.5)) * axis + np.sin(np.deg2rad(70.5)) * perp)
            polar_hs.append(("HG1", og1 + 0.96 * h_dir))

    elif resname == "TYR":
        oh, cz, ce1 = get_xyz("OH"), get_xyz("CZ"), get_xyz("CE1")
        if oh is not None and cz is not None:
            axis = _unit_vec(oh - cz)
            ref_dir = _unit_vec(ce1 - cz) if ce1 is not None else np.array([0.0, 1.0, 0.0])
            perp = _unit_vec(ref_dir - np.dot(ref_dir, axis) * axis)
            h_dir = _unit_vec(np.cos(np.deg2rad(70.5)) * axis + np.sin(np.deg2rad(70.5)) * perp)
            polar_hs.append(("HH", oh + 0.96 * h_dir))

    elif resname == "CYS":
        sg, cb, ca = get_xyz("SG"), get_xyz("CB"), get_xyz("CA")
        if sg is not None and cb is not None:
            ref_dir = _unit_vec(cb - ca) if ca is not None else np.array([0.0, 0.0, 1.0])
            axis = _unit_vec(sg - cb)
            perp = _unit_vec(ref_dir - np.dot(ref_dir, axis) * axis)
            h_dir = _unit_vec(np.cos(np.deg2rad(84.0)) * axis + np.sin(np.deg2rad(84.0)) * perp)
            polar_hs.append(("HG", sg + 1.34 * h_dir))

    elif resname == "TRP":
        ne1, cd1, ce2 = get_xyz("NE1"), get_xyz("CD1"), get_xyz("CE2")
        if ne1 is not None and cd1 is not None and ce2 is not None:
            bisector = _unit_vec(_unit_vec(ne1 - cd1) + _unit_vec(ne1 - ce2))
            polar_hs.append(("HE1", ne1 + 1.01 * bisector))

    elif resname == "HIS":
        nd1, cg, ce1, ne2, cd2 = get_xyz("ND1"), get_xyz("CG"), get_xyz("CE1"), get_xyz("NE2"), get_xyz("CD2")
        if nd1 is not None and cg is not None and ce1 is not None:
            b1 = _unit_vec(_unit_vec(nd1 - cg) + _unit_vec(nd1 - ce1))
            polar_hs.append(("HD1", nd1 + 1.01 * b1))
        if ne2 is not None and cd2 is not None and ce1 is not None:
            b2 = _unit_vec(_unit_vec(ne2 - cd2) + _unit_vec(ne2 - ce1))
            polar_hs.append(("HE2", ne2 + 1.01 * b2))

    elif resname == "ASN":
        nd2, cg, od1 = get_xyz("ND2"), get_xyz("CG"), get_xyz("OD1")
        if nd2 is not None and cg is not None:
            axis = _unit_vec(nd2 - cg)
            ref = _unit_vec(od1 - cg) if od1 is not None else np.array([1.0, 0.0, 0.0])
            perp = _unit_vec(ref - np.dot(ref, axis) * axis)
            polar_hs.append(("HD21", nd2 + 1.01 * _unit_vec(0.5 * axis + 0.866 * perp)))
            polar_hs.append(("HD22", nd2 + 1.01 * _unit_vec(0.5 * axis - 0.866 * perp)))

    elif resname == "GLN":
        ne2, cd, oe1 = get_xyz("NE2"), get_xyz("CD"), get_xyz("OE1")
        if ne2 is not None and cd is not None:
            axis = _unit_vec(ne2 - cd)
            ref = _unit_vec(oe1 - cd) if oe1 is not None else np.array([1.0, 0.0, 0.0])
            perp = _unit_vec(ref - np.dot(ref, axis) * axis)
            polar_hs.append(("HE21", ne2 + 1.01 * _unit_vec(0.5 * axis + 0.866 * perp)))
            polar_hs.append(("HE22", ne2 + 1.01 * _unit_vec(0.5 * axis - 0.866 * perp)))

    elif resname == "LYS":
        nz, ce, cd = get_xyz("NZ"), get_xyz("CE"), get_xyz("CD")
        if nz is not None and ce is not None:
            axis = _unit_vec(nz - ce)
            ref = _unit_vec(cd - ce) if cd is not None else np.array([1.0, 0.0, 0.0])
            u = _unit_vec(ref - np.dot(ref, axis) * axis)
            w = np.cross(axis, u)
            cos_t, sin_t = np.cos(np.deg2rad(70.5)), np.sin(np.deg2rad(70.5))
            for k, ang in enumerate([0.0, 2.0 * np.pi / 3.0, 4.0 * np.pi / 3.0], start=1):
                h_dir = _unit_vec(cos_t * axis + sin_t * (np.cos(ang) * u + np.sin(ang) * w))
                polar_hs.append((f"HZ{k}", nz + 1.01 * h_dir))

    elif resname == "ARG":
        ne, cd, cz = get_xyz("NE"), get_xyz("CD"), get_xyz("CZ")
        nh1, nh2 = get_xyz("NH1"), get_xyz("NH2")
        if ne is not None and cd is not None and cz is not None:
            b_ne = _unit_vec(_unit_vec(ne - cd) + _unit_vec(ne - cz))
            polar_hs.append(("HE", ne + 1.01 * b_ne))
        if cz is not None and ne is not None:
            for nh_name, nh_xyz, lbls in [("NH1", nh1, ("HH11", "HH12")), ("NH2", nh2, ("HH21", "HH22"))]:
                if nh_xyz is not None:
                    axis = _unit_vec(nh_xyz - cz)
                    ref = _unit_vec(ne - cz)
                    perp = _unit_vec(ref - np.dot(ref, axis) * axis)
                    polar_hs.append((lbls[0], nh_xyz + 1.01 * _unit_vec(0.5 * axis + 0.866 * perp)))
                    polar_hs.append((lbls[1], nh_xyz + 1.01 * _unit_vec(0.5 * axis - 0.866 * perp)))

    return polar_hs


def autodock_atom_type(element: str, atom_name: str, resname: str) -> str:
    """Assign AutoDock4 / AutoDock Vina atom type."""
    el = element.strip().upper()
    aname = atom_name.strip().upper()
    if (resname, aname) in AROMATIC_RESIDUE_ATOMS:
        return "A"
    if el == "C":
        return "C"
    if el == "N":
        if resname == "HIS" and aname in {"ND1", "NE2"}:
            return "NA"
        return "N"
    if el == "O":
        return "OA"
    if el == "S":
        return "SA"
    if el == "H":
        return "HD"
    if el in {"ZN", "MG", "CA", "MN", "FE", "CU"}:
        return el.capitalize() if len(el) == 2 else el
    return el or "C"


def lookup_charge(charge_model: str, resname: str, aname: str) -> float:
    """Retrieve partial charge for a residue atom under 'kollman' or 'gasteiger'."""
    table = KOLLMAN_CHARGES if charge_model == "kollman" else GASTEIGER_CHARGES
    if (resname, aname) in table:
        return table[(resname, aname)]
    if ("BACKBONE", aname) in table:
        return table[("BACKBONE", aname)]
    return 0.0


def convert_cleaned_pdb_to_pdbqt(
    cleaned_pdb_path: Path,
    output_pdbqt_path: Path,
    charge_model: str = "kollman",
) -> dict:
    """
    Convert a cleaned receptor (.pdb) to a rigid .pdbqt with explicit 3D polar hydrogens (HD)
    and partial charges ('kollman' or 'gasteiger').
    """
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("rec", str(cleaned_pdb_path))[0]

    lines_pdbqt = [
        f"REMARK  Rigid receptor prepared with explicit 3D polar HD atoms and {charge_model.upper()} charges\n"
    ]
    serial = 1
    hd_count = 0
    charge_values = []

    for chain in structure:
        prev_c_coord = None
        for res in chain:
            resname = res.get_resname().strip().upper()
            resseq = res.id[1]
            icode = res.id[2] if res.id[2] != " " else ""
            record = "HETATM" if res.id[0] != " " else "ATOM  "

            # 1. Heavy atoms (skip raw PDB hydrogens; polar HDs are built consistently below)
            for atom in res:
                aname = atom.get_name().strip().upper()
                el = (atom.element or aname[0]).strip().upper()
                if el == "H":
                    continue

                x, y, z = atom.get_coord()
                occ = atom.get_occupancy() if atom.get_occupancy() is not None else 1.0
                bfac = atom.get_bfactor() if atom.get_bfactor() is not None else 0.0

                q = lookup_charge(charge_model, resname, aname)
                charge_values.append(q)
                ad_type = autodock_atom_type(el, aname, resname)
                aname_fmt = f" {aname:<3s}" if len(aname) < 4 else f"{aname:<4s}"

                lines_pdbqt.append(
                    f"{record:<6s}{serial:5d} {aname_fmt:4s} {resname:<3s} {chain.id:1s}"
                    f"{resseq:4d}{icode:1s}   {x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{bfac:6.2f}    "
                    f"{q:+6.3f} {ad_type:<2s}\n"
                )
                serial += 1

            # 2. Explicit 3D polar hydrogens (HD) on standard amino acids
            if res.id[0] == " ":
                polar_hs = build_polar_hydrogens_for_residue(res, prev_c_coord)
                for h_name, h_xyz in polar_hs:
                    q = lookup_charge(charge_model, resname, h_name)
                    charge_values.append(q)
                    hd_count += 1
                    h_fmt = f" {h_name:<3s}" if len(h_name) < 4 else f"{h_name:<4s}"

                    lines_pdbqt.append(
                        f"ATOM  {serial:5d} {h_fmt:4s} {resname:<3s} {chain.id:1s}"
                        f"{resseq:4d}{icode:1s}   {h_xyz[0]:8.3f}{h_xyz[1]:8.3f}{h_xyz[2]:8.3f}  1.00  0.00    "
                        f"{q:+6.3f} HD\n"
                    )
                    serial += 1

                prev_c_coord = np.array(res["C"].get_coord(), dtype=float) if "C" in res else None
            else:
                prev_c_coord = None

        lines_pdbqt.append("TER\n")

    output_pdbqt_path.write_text("".join(lines_pdbqt), encoding="utf-8")

    return {
        "charge_model": charge_model.upper(),
        "total_atoms": len(charge_values),
        "polar_hd_atoms": hd_count,
        "charge_min": round(float(min(charge_values)), 3) if charge_values else 0.0,
        "charge_max": round(float(max(charge_values)), 3) if charge_values else 0.0,
        "net_charge": round(float(sum(charge_values)), 3),
    }


# ==========================================================
# PROJECT & IO FUNCTIONS
# ==========================================================

def load_project():
    project_dirs = sorted(Path(".").glob("*/project_config.json"))
    if len(project_dirs) == 0:
        raise FileNotFoundError("project_config.json not found.\nRun setup.py first.")
    with open(project_dirs[0], encoding="utf-8") as f:
        return json.load(f)


def download_pdb(pdb_id: str, output_file: Path):
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    response = requests.get(url, timeout=30)
    if response.status_code != 200:
        raise RuntimeError(f"Unable to download {pdb_id} from RCSB PDB.")
    output_file.write_text(response.text, encoding="utf-8")


def ask_parameter(text: str, default: str) -> str:
    value = input(f"{text} [{default}]: ").strip()
    return default if value == "" else value


def save_conf_file(
    conf_file: Path,
    center_x, center_y, center_z,
    size_x, size_y, size_z,
    exhaustiveness, num_modes, energy_range
):
    with open(conf_file, "w", encoding="utf-8") as f:
        f.write(f"center_x = {center_x}\n")
        f.write(f"center_y = {center_y}\n")
        f.write(f"center_z = {center_z}\n\n")
        f.write(f"size_x = {size_x}\n")
        f.write(f"size_y = {size_y}\n")
        f.write(f"size_z = {size_z}\n\n")
        f.write(f"exhaustiveness = {exhaustiveness}\n")
        f.write(f"num_modes = {num_modes}\n")
        f.write(f"energy_range = {energy_range}\n")


# ==========================================================
# MAIN
# ==========================================================

def main():
    print("\n====================================")
    print(" Receptor Preparation")
    print("====================================\n")

    config = load_project()
    project_dir = Path(config["project_path"])
    receptor_dir = project_dir / "receptor_docking"
    receptor_dir.mkdir(parents=True, exist_ok=True)

    print("Select input source:")
    print("\n1 - Local PDB file")
    print("2 - Download from PDB")

    option = input("\nOption: ").strip()
    original_pdb = receptor_dir / "receptor_original.pdb"

    if option == "1":
        pdb_file = Path(input("\nPDB file path: ").strip())
        if not pdb_file.exists():
            raise FileNotFoundError("PDB file not found.")
        shutil.copy(pdb_file, original_pdb)
    elif option == "2":
        pdb_id = input("\nPDB ID: ").strip().upper()
        print(f"\nDownloading {pdb_id}...")
        download_pdb(pdb_id, original_pdb)
    else:
        raise ValueError("Invalid option.")

    # Inspect available chains
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("raw", str(original_pdb))
    available_chains = [
        c.id for c in structure[0]
        if any(r.id[0] == " " for r in c)
    ]
    print(f"\nDetected protein chains: {available_chains}")
    chains_input = ask_parameter(
        "Chains to keep (comma-separated, e.g. A,B or ALL)",
        "ALL"
    ).upper()

    if chains_input == "ALL":
        selected_chains = set(available_chains)
    else:
        selected_chains = {c.strip() for c in chains_input.split(",") if c.strip()}
        invalid = selected_chains - set(available_chains)
        if invalid:
            raise ValueError(f"Chains not found in PDB: {invalid}. Available: {available_chains}")

    # Select partial charge model
    print("\nSelect partial charge model:")
    print("1 - Kollman (standard united-atom protein charges)")
    print("2 - Gasteiger (RDKit united-atom charges)")
    charge_opt = ask_parameter("Charge model option", "1")
    charge_model = "gasteiger" if charge_opt == "2" else "kollman"

    # Docking box parameters
    print("\nDocking box parameters")
    center_x = ask_parameter("center_x", "0")
    center_y = ask_parameter("center_y", "0")
    center_z = ask_parameter("center_z", "0")
    size_x = ask_parameter("size_x", "20")
    size_y = ask_parameter("size_y", "20")
    size_z = ask_parameter("size_z", "20")
    exhaustiveness = ask_parameter("exhaustiveness", "8")
    num_modes = ask_parameter("num_modes", "9")
    energy_range = ask_parameter("energy_range", "3")

    conf_file = receptor_dir / "conf.txt"
    save_conf_file(
        conf_file,
        center_x, center_y, center_z,
        size_x, size_y, size_z,
        exhaustiveness, num_modes, energy_range
    )

    # Clean PDB & build receptor.pdbqt with explicit 3D polar HD atoms + partial charges
    print(f"\nCleaning chains {sorted(selected_chains)}, adding 3D polar hydrogens (HD), and assigning {charge_model.upper()} charges...")
    cleaned_pdb = receptor_dir / "receptor_cleaned.pdb"
    receptor_pdbqt = receptor_dir / "receptor.pdbqt"

    io_pdb = PDBIO()
    io_pdb.set_structure(structure)
    io_pdb.save(str(cleaned_pdb), ChainReceptorSelector(selected_chains, keep_metals=True))

    charge_audit = convert_cleaned_pdb_to_pdbqt(
        cleaned_pdb,
        receptor_pdbqt,
        charge_model=charge_model
    )

    # Save metadata
    info = {
        "original_pdb": original_pdb.name,
        "cleaned_pdb": cleaned_pdb.name,
        "receptor_pdbqt": receptor_pdbqt.name,
        "kept_chains": sorted(selected_chains),
        "charge_audit": charge_audit,
        "center_x": center_x,
        "center_y": center_y,
        "center_z": center_z,
        "size_x": size_x,
        "size_y": size_y,
        "size_z": size_z,
        "exhaustiveness": exhaustiveness,
        "num_modes": num_modes,
        "energy_range": energy_range,
    }

    info_file = receptor_dir / "receptor_info.json"
    info_file.write_text(json.dumps(info, indent=4), encoding="utf-8")

    print("\n====================================")
    print(" Receptor Preparation Completed")
    print("====================================")
    print(f"\nKept chains        : {sorted(selected_chains)}")
    print(f"Charge model       : {charge_audit['charge_model']}")
    print(f"Total atoms        : {charge_audit['total_atoms']}")
    print(f"Polar H (HD) added : {charge_audit['polar_hd_atoms']}")
    print(f"Charge range       : [{charge_audit['charge_min']:+.3f}, {charge_audit['charge_max']:+.3f}]")
    print(f"Net receptor charge: {charge_audit['net_charge']:+.3f}")
    print(f"\nReceptor PDBQT     : {receptor_pdbqt}")
    print(f"Config             : {conf_file}")
    print(f"Metadata           : {info_file}\n")


if __name__ == "__main__":
    main()