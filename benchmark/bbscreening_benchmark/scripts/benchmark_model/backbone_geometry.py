"""Default geometry thresholds and batched bond angles and dihedrals in degrees."""

import numpy as np


THRESHOLDS = {
    "N_CA_A": [1.35, 1.55],
    "CA_C_A": [1.40, 1.65],
    "C_O_A": [1.15, 1.35],
    "C_N_A": [1.20, 1.45],
    "CA_CA_trans_A": [3.50, 4.10],
    "CA_CA_cis_A": [2.70, 3.40],
    "CA_C_N_deg": [105.0, 130.0],
    "C_N_CA_deg": [110.0, 135.0],
    "omega_max_deviation_deg": 30.0,
    "carbonyl_max_deviation_deg": 35.0,
    "adjacent_min_A": 1.65,
    "nonadjacent_min_A": 1.80,
    "receptor_vdw_fraction": 0.70,
}


def _angles(first, center, last):
    one = first - center
    two = last - center
    denominator = np.linalg.norm(one, axis=1) * np.linalg.norm(two, axis=1)
    values = np.full(len(first), np.nan, dtype=np.float64)
    valid = denominator != 0
    cosine = np.sum(one[valid] * two[valid], axis=1) / denominator[valid]
    values[valid] = np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))
    return values


def _dihedrals(first, second, third, fourth):
    first_bond = second - first
    middle_bond = third - second
    last_bond = fourth - third
    first_normal = np.cross(first_bond, middle_bond)
    last_normal = np.cross(middle_bond, last_bond)
    first_norm = np.linalg.norm(first_normal, axis=1)
    last_norm = np.linalg.norm(last_normal, axis=1)
    middle_norm = np.linalg.norm(middle_bond, axis=1)
    valid = (first_norm != 0) & (last_norm != 0) & (middle_norm != 0)
    values = np.full(len(first), np.nan, dtype=np.float64)
    first_unit = first_normal[valid] / first_norm[valid, None]
    last_unit = last_normal[valid] / last_norm[valid, None]
    middle_unit = middle_bond[valid] / middle_norm[valid, None]
    values[valid] = np.degrees(np.arctan2(
        np.sum(np.cross(first_unit, last_unit) * middle_unit, axis=1),
        np.sum(first_unit * last_unit, axis=1),
    ))
    return values
