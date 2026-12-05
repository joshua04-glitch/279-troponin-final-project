import numpy as np
import pandas as pd

chain_ids = {"1SPY": "A", "1AP4": "A", "1MXL": "C"}
backbone_atoms = ["N", "CA", "C", "O"]


def get_backbone_coords(model, chain_id):
    chain = model[chain_id]
    coords = []
    for res_id in range(1, 90):
        residue = chain[res_id]
        for atom_name in backbone_atoms:
            coords.append(residue[atom_name].coord)
    return np.array(coords, dtype=float)


def align_structures(mobile, reference):
    mobile_center = mobile.mean(axis=0)
    ref_center = reference.mean(axis=0)
    P = mobile - mobile_center
    Q = reference - ref_center
    H = P.T @ Q
    U, S, Vt = np.linalg.svd(H)
    R = U @ Vt
    if np.linalg.det(R) < 0:
        U[:, -1] *= -1
        R = U @ Vt
    aligned = P @ R + ref_center
    return aligned


def calculate_rmsd(mobile, reference):
    aligned = align_structures(mobile, reference)
    difference = aligned - reference
    squared_distances = np.sum(difference**2, axis=1)
    rmsd = np.sqrt(np.mean(squared_distances))
    return rmsd


def pairwise_rmsd(coords):
    n = len(coords)
    matrix = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            value = calculate_rmsd(coords[i], coords[j])

            matrix[i, j] = value
            matrix[j, i] = value
    return matrix


helix_ranges = {"A": (14, 25), "B": (38, 47), "C": (54, 64), "D": (74, 85)}


def get_helix_coords(model, chain_id, helix):
    chain = model[chain_id]
    start, end = helix_ranges[helix]
    coords = []
    for res_id in range(start, end + 1):
        coords.append(chain[res_id]["CA"].coord)
    return np.array(coords, dtype=float)


def calculate_helix_axis(coords):
    centered = coords - coords.mean(axis=0)
    U, S, Vt = np.linalg.svd(centered)
    axis = Vt[0]
    direction = coords[-1] - coords[0]
    if np.dot(axis, direction) < 0:
        axis = -axis
    return axis / np.linalg.norm(axis)


def calculate_angle(u, v):
    cosine = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
    cosine = np.clip(cosine, -1, 1)
    return np.degrees(np.arccos(cosine))


def interhelical_angle(model, chain_id, helix1, helix2):
    coords1 = get_helix_coords(model, chain_id, helix1)
    coords2 = get_helix_coords(model, chain_id, helix2)
    axis1 = calculate_helix_axis(coords1)
    axis2 = calculate_helix_axis(coords2)
    return calculate_angle(axis1, axis2)


from Bio.PDB.SASA import ShrakeRupley

patch_residues = [20, 23, 24, 26, 27, 36, 41, 44, 48, 57, 60, 77, 80, 81]


def prepare_sasa_model(model, chain_id, include_tni=False):
    clean_model = model.copy()
    allowed_chains = [chain_id]
    if include_tni:
        allowed_chains.append("I")
    for chain in list(clean_model):
        if chain.id not in allowed_chains:
            clean_model.detach_child(chain.id)
            continue
        for residue in list(chain):
            if residue.id[0] != " ":
                chain.detach_child(residue.id)
                continue
            for atom in list(residue):
                if atom.element in ["H", "D"]:
                    residue.detach_child(atom.id)
    return clean_model


def calculate_sasa(model, chain_id, include_tni=False, n_points=300):
    clean_model = prepare_sasa_model(model, chain_id, include_tni)
    sr = ShrakeRupley(probe_radius=1.4, n_points=n_points)
    sr.compute(clean_model, level="R")
    chain = clean_model[chain_id]
    residue_sasa = {residue.id[1]: residue.sasa for residue in chain}
    total_sasa = sum(residue_sasa.values())
    patch_sasa = sum(residue_sasa[r] for r in patch_residues)
    return total_sasa, patch_sasa, residue_sasa
