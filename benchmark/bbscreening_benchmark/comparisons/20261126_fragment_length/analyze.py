"""Deconfounded fragment-length diagnostic across RFD4 3-8mer cyclic and linear pools.

Performs three unified evaluations in a single pass over raw generated structures:
  A. Window-count deconfounding (blind interior / random 5mer and 3mer slices, fixed
     offsets, per-position hit profiles, and equal-residue budgets).
  B. Receptor-clash whole-fragment admission (fragment_stitch geometry criterion) and
     per-residue receptor contact density / dangling-end diagnostics.
  C. Native complex secondary-structure stratification (full-complex Kabsch-Sander DSSP
     with chain-break and cyclic-closure awareness).
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import json
import os
from pathlib import Path
import sys
from time import perf_counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import cKDTree
import yaml

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[4]
BENCHMARK_SCRIPTS = REPO_ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model"
sys.path.insert(0, str(BENCHMARK_SCRIPTS))
sys.path.insert(0, str(REPO_ROOT / "src"))

import analysis  # noqa: E402
from table_io import timestamp
import benchmark_common as common  # noqa: E402
import compact_rmsd  # noqa: E402


L1_THRESHOLDS = (1.0, 1.5, 2.0)
WINDOW_THRESHOLDS = (1.5, 2.0, 2.5)
SS_4STATES = ("H", "E", "T", "C")
SS_3STATES = ("Helix", "Strand", "Turn_Coil")


def write_csv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        if fields:
            with path.open("wt", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
                writer.writeheader()
        return
    fields = fields or list(rows[0].keys())
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def kabsch_sander_dssp(
    bb_coords: np.ndarray,
    prev_idx: np.ndarray,
    next_idx: np.ndarray,
    is_proline: np.ndarray,
) -> np.ndarray:
    """Assign 4-state secondary structure (H/E/T/C) on a full complex via Kabsch-Sander H-bonds.

    Respects chain breaks and cyclic peptide closure via explicit prev_idx / next_idx maps,
    and captures both intra-peptide secondary structure and inter-chain beta-sheet augmentation.
    """
    n_res = len(bb_coords)
    prev_idx = np.asarray(prev_idx, dtype=np.int32)
    next_idx = np.asarray(next_idx, dtype=np.int32)
    is_proline = np.asarray(is_proline, dtype=bool)

    has_h = (prev_idx >= 0) & (~is_proline)
    amide_h = np.full((n_res, 3), np.nan, dtype=float)
    valid_h = np.flatnonzero(has_h)
    if len(valid_h):
        co_vec = bb_coords[prev_idx[valid_h], 2] - bb_coords[prev_idx[valid_h], 3]
        co_norm = np.linalg.norm(co_vec, axis=1, keepdims=True)
        good = co_norm[:, 0] > 1e-6
        valid_h = valid_h[good]
        amide_h[valid_h] = bb_coords[valid_h, 0] + 1.01 * (co_vec[good] / co_norm[good])

    c_xyz = bb_coords[:, 2]
    o_xyz = bb_coords[:, 3]
    n_xyz = bb_coords[:, 0]
    don_idx = np.flatnonzero(np.isfinite(amide_h[:, 0]))
    hb = np.zeros((n_res, n_res), dtype=bool)
    if len(don_idx):
        d_on = np.linalg.norm(o_xyz[:, None, :] - n_xyz[None, don_idx, :], axis=-1)
        d_ch = np.linalg.norm(c_xyz[:, None, :] - amide_h[None, don_idx, :], axis=-1)
        d_oh = np.linalg.norm(o_xyz[:, None, :] - amide_h[None, don_idx, :], axis=-1)
        d_cn = np.linalg.norm(c_xyz[:, None, :] - n_xyz[None, don_idx, :], axis=-1)
        with np.errstate(divide="ignore", invalid="ignore"):
            energy = 0.084 * 332.0 * (1.0 / d_on + 1.0 / d_ch - 1.0 / d_oh - 1.0 / d_cn)
        i_grid = np.arange(n_res)[:, None]
        j_grid = don_idx[None, :]
        forbidden = (
            (i_grid == j_grid)
            | (prev_idx[None, don_idx] == i_grid)
            | (next_idx[None, don_idx] == i_grid)
        )
        hb[:, don_idx] = (
            (energy < -0.5)
            & (~forbidden)
            & (d_on > 0.5)
            & (d_ch > 0.5)
            & (d_oh > 0.5)
            & (d_cn > 0.5)
        )

    def step_forward(indices: np.ndarray, steps: int) -> np.ndarray:
        cur = indices.copy()
        for _ in range(steps):
            valid = cur >= 0
            nxt = np.full_like(cur, -1)
            nxt[valid] = next_idx[cur[valid]]
            cur = nxt
        return cur

    base = np.arange(n_res, dtype=np.int32)
    turns = {}
    for span in (3, 4, 5):
        target = step_forward(base, span)
        t_mask = np.zeros(n_res, dtype=bool)
        ok = target >= 0
        t_mask[ok] = hb[base[ok], target[ok]]
        turns[span] = t_mask

    def helix_mask(span: int) -> np.ndarray:
        t_mask = turns[span]
        starts = np.zeros(n_res, dtype=bool)
        valid = prev_idx >= 0
        starts[valid] = t_mask[prev_idx[valid]] & t_mask[valid]
        mask = np.zeros(n_res, dtype=bool)
        for idx in np.flatnonzero(starts):
            cur = int(idx)
            for _ in range(span):
                if cur < 0:
                    break
                mask[cur] = True
                cur = int(next_idx[cur])
        return mask

    h4 = helix_mask(4)
    h3 = helix_mask(3)
    h5 = helix_mask(5)

    bridge = np.zeros(n_res, dtype=bool)
    for i in range(n_res):
        pi, ni = int(prev_idx[i]), int(next_idx[i])
        n2i = int(next_idx[ni]) if ni >= 0 else -1
        p2i = int(prev_idx[pi]) if pi >= 0 else -1
        # Only need to inspect j where an H-bond involving (pi, i, ni) could exist
        candidates = set()
        for src in (pi, i, ni):
            if src >= 0:
                candidates.update(np.flatnonzero(hb[src]).tolist())
                candidates.update(np.flatnonzero(hb[:, src]).tolist())
        expanded = set()
        for c in candidates:
            expanded.add(c)
            if prev_idx[c] >= 0:
                expanded.add(int(prev_idx[c]))
            if next_idx[c] >= 0:
                expanded.add(int(next_idx[c]))
        for j in expanded:
            if j == i or j == pi or j == ni or j == n2i or j == p2i:
                continue
            pj, nj = int(prev_idx[j]), int(next_idx[j])
            antipar = (hb[i, j] and hb[j, i]) or (
                pi >= 0 and nj >= 0 and pj >= 0 and ni >= 0 and hb[pi, nj] and hb[pj, ni]
            )
            par = (pi >= 0 and ni >= 0 and hb[pi, j] and hb[j, ni]) or (
                pj >= 0 and nj >= 0 and hb[pj, i] and hb[i, nj]
            )
            if antipar or par:
                bridge[i] = True
                break

    in_turn = np.zeros(n_res, dtype=bool)
    for span in (3, 4, 5):
        for idx in np.flatnonzero(turns[span]):
            cur = int(next_idx[idx])
            for _ in range(span - 1):
                if cur < 0:
                    break
                in_turn[cur] = True
                cur = int(next_idx[cur])

    ss = np.full(n_res, "C", dtype="<U1")
    ss[in_turn] = "T"
    ss[h5] = "H"
    ss[h3] = "H"
    ss[bridge] = "E"
    ss[h4] = "H"
    return ss


def load_receptor_and_native_ss(
    row: dict,
    cohort: str,
    native_peptide_bb: np.ndarray,
    native_records: list[dict],
    peptide_edges: list[bool],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Load exact fragment_stitch receptor heavy atoms/residue IDs and native peptide DSSP.

    Matches fragment_stitch/scripts/prepare_cohort.py and library.load_reference:
      - cyclic: all non-H atoms across residues in row["receptor_pdb"]
      - linear: all non-H atoms across retained receptor residues in row["pdb_path"]
    """
    rec_chains: list[list] = []
    if cohort == "cyclic":
        rec_struct = common.read_structure(row["receptor_pdb"])[0]
        rec_coords, rec_ids = [], []
        ordinal = 0
        for ch in rec_struct:
            ch_res = common.backbone_residues(ch)
            if ch_res:
                rec_chains.append(ch_res)
            for residue in ch:
                for atom in residue:
                    if not atom.element.is_hydrogen:
                        rec_coords.append([atom.pos.x, atom.pos.y, atom.pos.z])
                        rec_ids.append(ordinal)
                ordinal += 1
    else:
        native_model = common.read_structure(row["pdb_path"])[0]
        all_rec = common.backbone_residues(native_model[row["receptor_chain"]])
        retained = common.retained_indices(row)
        rec_coords, rec_ids = [], []
        cur_chain: list = []
        prev_r = None
        for ordinal, idx in enumerate(retained):
            residue = all_rec[idx]
            if prev_r is not None and idx != prev_r + 1:
                rec_chains.append(cur_chain)
                cur_chain = []
            cur_chain.append(residue)
            prev_r = idx
            for atom in residue:
                if not atom.element.is_hydrogen:
                    rec_coords.append([atom.pos.x, atom.pos.y, atom.pos.z])
                    rec_ids.append(ordinal)
        if cur_chain:
            rec_chains.append(cur_chain)

    rec_heavy_xyz = np.asarray(rec_coords, dtype=float)
    rec_res_ids = np.asarray(rec_ids, dtype=np.int32)

    coords_list, prev_list, next_list, pro_list = [], [], [], []
    offset = 0
    for ch in rec_chains:
        cbb = common.backbone(ch)
        n = len(ch)
        for i in range(n):
            coords_list.append(cbb[i])
            p_i = (offset + i - 1) if (i > 0 and np.linalg.norm(cbb[i - 1, 2] - cbb[i, 0]) < 2.0) else -1
            n_i = (offset + i + 1) if (i + 1 < n and np.linalg.norm(cbb[i, 2] - cbb[i + 1, 0]) < 2.0) else -1
            prev_list.append(p_i)
            next_list.append(n_i)
            pro_list.append(ch[i].name == "PRO")
        offset += n

    pep_start = offset
    n_pep = len(native_peptide_bb)
    for i in range(n_pep):
        coords_list.append(native_peptide_bb[i])
        if i > 0 and peptide_edges[i - 1]:
            p_i = pep_start + i - 1
        elif i == 0 and peptide_edges[n_pep - 1]:
            p_i = pep_start + n_pep - 1
        else:
            p_i = -1
        if i + 1 < n_pep and peptide_edges[i]:
            n_i = pep_start + i + 1
        elif i == n_pep - 1 and peptide_edges[n_pep - 1]:
            n_i = pep_start
        else:
            n_i = -1
        prev_list.append(p_i)
        next_list.append(n_i)
        aa = native_records[i].get("amino_acid", "")
        resn = native_records[i].get("resname", "")
        pro_list.append(aa == "P" or resn == "PRO")

    complex_ss = kabsch_sander_dssp(
        np.asarray(coords_list, dtype=float),
        np.asarray(prev_list, dtype=np.int32),
        np.asarray(next_list, dtype=np.int32),
        np.asarray(pro_list, dtype=bool),
    )
    return rec_heavy_xyz, rec_res_ids, complex_ss[pep_start:]


def classify_window_ss(residue_ss: np.ndarray) -> str:
    """Classify a k-residue window into Helix / Strand / Turn_Coil by >=60% majority."""
    n = len(residue_ss)
    min_major = int(np.ceil(0.6 * n))
    if int(np.sum(residue_ss == "H")) >= min_major:
        return "Helix"
    if int(np.sum(residue_ss == "E")) >= min_major:
        return "Strand"
    return "Turn_Coil"


def window_candidates_from_sq(
    sq: np.ndarray,
    win_indices: np.ndarray,
    k: int,
) -> np.ndarray:
    """Compute (L - k + 1, n_win_k) exact 4k-atom RMSDs from per-residue squared error sq (L, N)."""
    n_gen = sq.shape[0]
    n_starts = n_gen - k + 1
    if n_starts <= 0 or len(win_indices) == 0:
        return np.empty((max(0, n_starts), len(win_indices)), dtype=np.float32)
    starts = np.arange(n_starts)[:, None]
    acc = np.zeros((n_starts, len(win_indices)), dtype=np.float64)
    for d in range(k):
        acc += sq[starts + d, win_indices[None, :, d]]
    return np.sqrt(acc / k).astype(np.float32)


def compute_coverage_metrics(
    min_l1: np.ndarray,
    min_l3: np.ndarray | None,
    min_l5: np.ndarray | None,
    interface: np.ndarray,
    idx_l3: np.ndarray,
    cnt_l3: np.ndarray,
    idx_l5: np.ndarray,
    cnt_l5: np.ndarray,
) -> dict:
    """Compute target-level coverage and recall matching export_final.py exact semantics."""
    n_iface = int(interface.sum())
    out = {"n_iface": n_iface}
    iface_l1 = min_l1[interface]
    for t in L1_THRESHOLDS:
        tag = f"{t:.1f}".replace(".", "p")
        hit = int(np.count_nonzero(iface_l1 < t))
        out[f"L1_cov_{tag}A_hits"] = hit
        out[f"L1_cov_{tag}A_pct"] = 100.0 * hit / n_iface if n_iface else np.nan

    for k, min_w, idx_w, cnt_w in (
        (3, min_l3, idx_l3, cnt_l3),
        (5, min_l5, idx_l5, cnt_l5),
    ):
        iface_win_mask = cnt_w > 0
        n_iface_win = int(iface_win_mask.sum())
        out[f"L{k}_n_iface_win"] = n_iface_win
        for t in WINDOW_THRESHOLDS:
            tag = f"{t:.1f}".replace(".", "p")
            if min_w is None or len(idx_w) == 0:
                out[f"L{k}_cov_{tag}A_hits"] = 0
                out[f"L{k}_cov_{tag}A_pct"] = np.nan
                out[f"L{k}_rec_{tag}A_hits"] = 0
                out[f"L{k}_rec_{tag}A_pct"] = np.nan
                continue
            matched = min_w < t
            if np.any(matched):
                pos = np.unique(idx_w[matched, :k])
                cov_hits = int(interface[pos].sum())
            else:
                cov_hits = 0
            rec_hits = int(np.count_nonzero(min_w[iface_win_mask] < t)) if n_iface_win else 0
            out[f"L{k}_cov_{tag}A_hits"] = cov_hits
            out[f"L{k}_cov_{tag}A_pct"] = 100.0 * cov_hits / n_iface if n_iface else np.nan
            out[f"L{k}_rec_{tag}A_hits"] = rec_hits
            out[f"L{k}_rec_{tag}A_pct"] = 100.0 * rec_hits / n_iface_win if n_iface_win else np.nan
    return out


def compute_ss_hits(
    min_l1: np.ndarray,
    min_l3: np.ndarray | None,
    min_l5: np.ndarray | None,
    interface: np.ndarray,
    pep_ss: np.ndarray,
    idx_l3: np.ndarray,
    cnt_l3: np.ndarray,
    ss_l3: np.ndarray,
    idx_l5: np.ndarray,
    cnt_l5: np.ndarray,
    ss_l5: np.ndarray,
) -> dict:
    """Count hits and denominators per native secondary-structure stratum for one target."""
    result = {"res4": {}, "res3": {}, "win3": {}, "win5": {}}
    q3_map = {"H": "Helix", "E": "Strand", "T": "Turn_Coil", "C": "Turn_Coil"}
    pep_q3 = np.asarray([q3_map[s] for s in pep_ss])

    for st in SS_4STATES:
        mask = interface & (pep_ss == st)
        n = int(mask.sum())
        result["res4"][st] = {
            "n": n,
            "L1_1p5_hits": int(np.count_nonzero(min_l1[mask] < 1.5)) if n else 0,
            "L1_2p0_hits": int(np.count_nonzero(min_l1[mask] < 2.0)) if n else 0,
        }
    for st in SS_3STATES:
        mask = interface & (pep_q3 == st)
        n = int(mask.sum())
        l3_cov_hits = 0
        if min_l3 is not None and len(idx_l3) and n:
            matched = min_l3 < 2.5
            if np.any(matched):
                pos = np.unique(idx_l3[matched, :3])
                l3_cov_hits = int(mask[pos].sum())
        l5_cov_hits = 0
        if min_l5 is not None and len(idx_l5) and n:
            matched = min_l5 < 2.5
            if np.any(matched):
                pos = np.unique(idx_l5[matched, :5])
                l5_cov_hits = int(mask[pos].sum())
        result["res3"][st] = {
            "n": n,
            "L1_1p5_hits": int(np.count_nonzero(min_l1[mask] < 1.5)) if n else 0,
            "L1_2p0_hits": int(np.count_nonzero(min_l1[mask] < 2.0)) if n else 0,
            "L3_2p5_cov_hits": l3_cov_hits,
            "L5_2p5_cov_hits": l5_cov_hits,
        }

    for key, min_w, cnt_w, ss_w in (
        ("win3", min_l3, cnt_l3, ss_l3),
        ("win5", min_l5, cnt_l5, ss_l5),
    ):
        for st in SS_3STATES:
            mask = (cnt_w > 0) & (ss_w == st)
            n = int(mask.sum())
            hits_2p5 = int(np.count_nonzero(min_w[mask] < 2.5)) if (min_w is not None and n) else 0
            hits_2p0 = int(np.count_nonzero(min_w[mask] < 2.0)) if (min_w is not None and n) else 0
            result[key][st] = {"n": n, "rec_2p5_hits": hits_2p5, "rec_2p0_hits": hits_2p0}
    return result


def interior_offsets(length: int, slice_len: int) -> list[int]:
    """Return symmetric center-most offset(s) for slicing slice_len from length."""
    n_offsets = length - slice_len + 1
    if n_offsets <= 0:
        return []
    mid = (n_offsets - 1) / 2.0
    lo, hi = int(np.floor(mid)), int(np.ceil(mid))
    return [lo] if lo == hi else [lo, hi]


def process_target(job: tuple) -> dict:
    """Single-pass processing of one (cohort, length, target) benchmark bundle."""
    cohort, length, cid, npz_path_str, cfg = job
    npz_path = Path(npz_path_str)
    clash_cutoff = float(cfg["receptor_clash_cutoff_A"])
    contact_cutoff = float(cfg["receptor_contact_cutoff_A"])
    repeats = int(cfg["repeats"])
    budgets = [int(b) for b in cfg["equal_residue_budgets"]]
    base_seed = int(cfg["seed"])

    with np.load(npz_path, allow_pickle=False) as bundle:
        metadata = json.loads(str(bundle["metadata_json"]))
        rmsd_stored = bundle["rmsd_A"]
        starts_stored = bundle["best_generated_start"]
        gstatus = bundle["geometry_status"]
        paths = bundle["generated_path"]
        wlen = bundle["window_length"]
        widx = bundle["native_indices"]
        wcnt = bundle["interface_count"]
        stored_res_min = bundle["residue_min_rmsd"]
        stored_win_min = bundle["window_min_rmsd"]

    task_rows = metadata["task_rows"]
    row0 = task_rows[0]
    native_rec_bb, native_pep_bb, native_records, peptide_edges = compact_rmsd._reference(row0, 5.0)
    interface = np.asarray([r["is_interface"] in (True, "True") for r in native_records], dtype=bool)
    n_hotspots, n_samples = gstatus.shape

    rec_heavy_xyz, rec_res_ids, pep_ss = load_receptor_and_native_ss(
        row0, cohort, native_pep_bb, native_records, peptide_edges
    )
    receptor_tree = cKDTree(rec_heavy_xyz)

    # Window index groups for L1, L3, L5
    pos_l1 = np.flatnonzero(wlen == 1)
    idx_l1 = widx[pos_l1, :1]
    pos_l3 = np.flatnonzero(wlen == 3)
    idx_l3 = widx[pos_l3, :3]
    cnt_l3 = wcnt[pos_l3]
    ss_l3 = np.asarray([classify_window_ss(pep_ss[row]) for row in idx_l3], dtype="<U16") if len(idx_l3) else np.empty(0, dtype="<U16")

    pos_l5 = np.flatnonzero(wlen == 5)
    idx_l5 = widx[pos_l5, :5]
    cnt_l5 = wcnt[pos_l5]
    ss_l5 = np.asarray([classify_window_ss(pep_ss[row]) for row in idx_l5], dtype="<U16") if len(idx_l5) else np.empty(0, dtype="<U16")

    # Allocate candidate tensors only for L1, L3, L5
    cand_l1 = np.full((n_hotspots, n_samples, length, len(pos_l1)), np.inf, dtype=np.float32)
    cand_l3 = (
        np.full((n_hotspots, n_samples, length - 2, len(pos_l3)), np.inf, dtype=np.float32)
        if length >= 3 and len(pos_l3)
        else None
    )
    cand_l5 = (
        np.full((n_hotspots, n_samples, length - 4, len(pos_l5)), np.inf, dtype=np.float32)
        if length >= 5 and len(pos_l5)
        else None
    )

    passed_mask = gstatus == "passed"
    res_clash = np.zeros((n_hotspots, n_samples, length), dtype=bool)
    res_min_dist = np.full((n_hotspots, n_samples, length), np.nan, dtype=np.float32)
    res_contacts = np.zeros((n_hotspots, n_samples, length), dtype=np.int16)
    frag_unique_contacts = np.zeros((n_hotspots, n_samples), dtype=np.int16)

    mapping_cache: dict[str, list[dict] | None] = {}
    max_verify_diff = 0.0
    n_verified = 0

    for h in range(n_hotspots):
        row = task_rows[h]
        mpath = row.get("model_residue_mapping") or ""
        if mpath not in mapping_cache:
            mapping_cache[mpath] = common.read_csv(mpath) if mpath else None
        mapping = mapping_cache[mpath]
        for s in range(n_samples):
            if not passed_mask[h, s]:
                continue
            xyz, _, _ = analysis.sample_backbone(
                str(paths[h, s]),
                row,
                native_rec_bb,
                peptide_length=length,
                mapping=mapping,
                allow_unknown=True,
            )
            sq = np.mean(np.sum((xyz[:, None] - native_pep_bb[None]) ** 2, axis=-1), axis=-1)
            c1 = np.sqrt(sq[:, idx_l1[:, 0]]).astype(np.float32)
            cand_l1[h, s] = c1
            diff1 = float(np.max(np.abs(c1.min(axis=0) - rmsd_stored[h, s, pos_l1])))
            if diff1 > max_verify_diff:
                max_verify_diff = diff1
            if cand_l3 is not None:
                c3 = window_candidates_from_sq(sq, idx_l3, 3)
                cand_l3[h, s] = c3
                diff3 = float(np.max(np.abs(c3.min(axis=0) - rmsd_stored[h, s, pos_l3])))
                if diff3 > max_verify_diff:
                    max_verify_diff = diff3
            if cand_l5 is not None:
                c5 = window_candidates_from_sq(sq, idx_l5, 5)
                cand_l5[h, s] = c5
                diff5 = float(np.max(np.abs(c5.min(axis=0) - rmsd_stored[h, s, pos_l5])))
                if diff5 > max_verify_diff:
                    max_verify_diff = diff5
            n_verified += 1

            flat_xyz = xyz.reshape(-1, 3)
            dists = receptor_tree.query(flat_xyz)[0].reshape(length, 4)
            r_min = dists.min(axis=1)
            res_min_dist[h, s] = r_min.astype(np.float32)
            res_clash[h, s] = r_min < clash_cutoff

            neighbors = receptor_tree.query_ball_point(flat_xyz, contact_cutoff)
            frag_rec_set: set[int] = set()
            for p in range(length):
                res_set: set[int] = set()
                base_a = 4 * p
                for a in range(base_a, base_a + 4):
                    for idx_atom in neighbors[a]:
                        res_set.add(int(rec_res_ids[idx_atom]))
                res_contacts[h, s, p] = len(res_set)
                frag_rec_set.update(res_set)
            frag_unique_contacts[h, s] = len(frag_rec_set)

    if max_verify_diff > 1e-3:
        raise ValueError(f"Recomputed RMSD mismatch for {cohort}/{length}mer/{cid}: {max_verify_diff}")

    # Admission masks
    full_rec_pass = passed_mask & (~res_clash.any(axis=2))
    n_gen = int(n_hotspots * n_samples)
    n_passed = int(passed_mask.sum())
    n_full_admitted = int(full_rec_pass.sum())

    # Verify stored_res_min & stored_win_min consistency on full fragment (geom_only)
    full_l1_per_sample = cand_l1.min(axis=2)  # (H, S, N)
    full_l3_per_sample = cand_l3.min(axis=2) if cand_l3 is not None else None
    full_l5_per_sample = cand_l5.min(axis=2) if cand_l5 is not None else None
    if n_passed > 0:
        res_diff = float(np.max(np.abs(full_l1_per_sample.min(axis=(0, 1)) - stored_res_min)))
        if res_diff > 1e-3:
            raise ValueError(f"residue_min_rmsd mismatch on {cohort}/{length}mer/{cid}: {res_diff}")

    # Helper to evaluate any per-sample tensor under geom_only & full_admitted
    def eval_mode(s_l1, s_l3, s_l5, mask_2d):
        m = mask_2d[:, :, None]
        min_l1 = np.where(m, s_l1, np.inf).min(axis=(0, 1))
        min_l3 = np.where(m, s_l3, np.inf).min(axis=(0, 1)) if s_l3 is not None else None
        min_l5 = np.where(m, s_l5, np.inf).min(axis=(0, 1)) if s_l5 is not None else None
        cov = compute_coverage_metrics(min_l1, min_l3, min_l5, interface, idx_l3, cnt_l3, idx_l5, cnt_l5)
        ss = compute_ss_hits(min_l1, min_l3, min_l5, interface, pep_ss, idx_l3, cnt_l3, ss_l3, idx_l5, cnt_l5, ss_l5)
        return cov, ss

    # Deterministic per-(cohort, length, cid) RNG seed
    target_seed = (
        base_seed
        + (0 if cohort == "cyclic" else 100000)
        + length * 1000
        + sum((i + 1) * ord(ch) for i, ch in enumerate(cid))
    )
    rng = np.random.default_rng(target_seed)

    # ---- Part A1/A2: 5mer deconfounding (for L >= 5) ----
    deconfound_5mer = {}
    ss_5mer = {}
    if length >= 5:
        n_off5 = length - 4
        # Full fragment baseline
        for filt_name, filt_mask in (("geom_only", passed_mask), ("full_admitted", full_rec_pass)):
            cov, ss = eval_mode(full_l1_per_sample, full_l3_per_sample, full_l5_per_sample, filt_mask)
            deconfound_5mer[(filt_name, "full_fragment", 0)] = cov
            ss_5mer[(filt_name, "full_fragment", 0)] = ss

        # Fixed offsets 0..L-5
        for o in range(n_off5):
            sl1 = cand_l1[:, :, o : o + 5, :].min(axis=2)
            sl3 = cand_l3[:, :, o : o + 3, :].min(axis=2) if cand_l3 is not None else None
            sl5 = cand_l5[:, :, o, :] if cand_l5 is not None else None
            slice_rec_pass = passed_mask & (~res_clash[:, :, o : o + 5].any(axis=2))
            for filt_name, filt_mask in (
                ("geom_only", passed_mask),
                ("full_admitted", full_rec_pass),
                ("slice_admitted", slice_rec_pass),
            ):
                cov, ss = eval_mode(sl1, sl3, sl5, filt_mask)
                deconfound_5mer[(filt_name, f"offset_{o}", 0)] = cov
                if filt_name in ("geom_only", "full_admitted"):
                    ss_5mer[(filt_name, f"offset_{o}", 0)] = ss

        # Blind interior 5mer & blind random 1-of-(L-4) 5mer across repeats
        int5_offs = interior_offsets(length, 5)
        all5_offs = list(range(n_off5))
        h_idx = np.arange(n_hotspots)[:, None]
        s_idx = np.arange(n_samples)[None, :]
        for mode_name, pool_offs in (("blind_interior_5mer", int5_offs), ("blind_random_5mer", all5_offs)):
            n_rep = 1 if len(pool_offs) == 1 else repeats
            for rep in range(n_rep):
                if len(pool_offs) == 1:
                    chosen = np.full((n_hotspots, n_samples), pool_offs[0], dtype=np.int32)
                else:
                    chosen = rng.choice(pool_offs, size=(n_hotspots, n_samples))
                # Gather slice tensors for chosen offset per (h, s)
                sl1 = np.full((n_hotspots, n_samples, len(pos_l1)), np.inf, dtype=np.float32)
                sl3 = np.full((n_hotspots, n_samples, len(pos_l3)), np.inf, dtype=np.float32) if cand_l3 is not None else None
                sl5 = np.full((n_hotspots, n_samples, len(pos_l5)), np.inf, dtype=np.float32) if cand_l5 is not None else None
                slice_clash = np.zeros((n_hotspots, n_samples), dtype=bool)
                for o in pool_offs:
                    sel = chosen == o
                    if not np.any(sel):
                        continue
                    sl1[sel] = cand_l1[sel, o : o + 5, :].min(axis=1)
                    if sl3 is not None:
                        sl3[sel] = cand_l3[sel, o : o + 3, :].min(axis=1)
                    if sl5 is not None:
                        sl5[sel] = cand_l5[sel, o, :]
                    slice_clash[sel] = res_clash[sel, o : o + 5].any(axis=1)
                slice_rec_pass = passed_mask & (~slice_clash)
                for filt_name, filt_mask in (
                    ("geom_only", passed_mask),
                    ("full_admitted", full_rec_pass),
                    ("slice_admitted", slice_rec_pass),
                ):
                    cov, ss = eval_mode(sl1, sl3, sl5, filt_mask)
                    deconfound_5mer[(filt_name, mode_name, rep)] = cov
                    if filt_name in ("geom_only", "full_admitted"):
                        ss_5mer[(filt_name, mode_name, rep)] = ss

    # ---- Part A1/A2 extended: 3mer deconfounding (for all L = 3..8) ----
    deconfound_3mer = {}
    ss_3mer = {}
    n_off3 = length - 2
    for filt_name, filt_mask in (("geom_only", passed_mask), ("full_admitted", full_rec_pass)):
        cov, ss = eval_mode(full_l1_per_sample, full_l3_per_sample, full_l5_per_sample, filt_mask)
        deconfound_3mer[(filt_name, "full_fragment", 0)] = cov
        ss_3mer[(filt_name, "full_fragment", 0)] = ss

    int3_offs = interior_offsets(length, 3)
    all3_offs = list(range(n_off3))
    for mode_name, pool_offs in (("blind_interior_3mer", int3_offs), ("blind_random_3mer", all3_offs)):
        n_rep = 1 if len(pool_offs) == 1 else repeats
        for rep in range(n_rep):
            if len(pool_offs) == 1:
                chosen = np.full((n_hotspots, n_samples), pool_offs[0], dtype=np.int32)
            else:
                chosen = rng.choice(pool_offs, size=(n_hotspots, n_samples))
            sl1 = np.full((n_hotspots, n_samples, len(pos_l1)), np.inf, dtype=np.float32)
            sl3 = np.full((n_hotspots, n_samples, len(pos_l3)), np.inf, dtype=np.float32) if cand_l3 is not None else None
            slice_clash = np.zeros((n_hotspots, n_samples), dtype=bool)
            for o in pool_offs:
                sel = chosen == o
                if not np.any(sel):
                    continue
                sl1[sel] = cand_l1[sel, o : o + 3, :].min(axis=1)
                if sl3 is not None:
                    sl3[sel] = cand_l3[sel, o, :]
                slice_clash[sel] = res_clash[sel, o : o + 3].any(axis=1)
            slice_rec_pass = passed_mask & (~slice_clash)
            for filt_name, filt_mask in (
                ("geom_only", passed_mask),
                ("full_admitted", full_rec_pass),
                ("slice_admitted", slice_rec_pass),
            ):
                cov, ss = eval_mode(sl1, sl3, None, filt_mask)
                deconfound_3mer[(filt_name, mode_name, rep)] = cov
                if filt_name in ("geom_only", "full_admitted"):
                    ss_3mer[(filt_name, mode_name, rep)] = ss

    # ---- Part A3: Equal-residue budgets (prefix + random subsampling) ----
    equal_budget = {}
    for budget in budgets:
        n_sub = min(n_samples, max(1, int(round(budget / length))))
        for filt_name, filt_mask in (("geom_only", passed_mask), ("full_admitted", full_rec_pass)):
            # Prefix 0..n_sub-1
            pmask = np.zeros_like(filt_mask)
            pmask[:, :n_sub] = filt_mask[:, :n_sub]
            cov_p, _ = eval_mode(full_l1_per_sample, full_l3_per_sample, full_l5_per_sample, pmask)
            equal_budget[(filt_name, budget, n_sub, "prefix", 0)] = cov_p

            # Random subsampling without replacement per hotspot, repeats times
            n_rep = 1 if n_sub == n_samples else repeats
            for rep in range(n_rep):
                if n_sub == n_samples:
                    rmask = filt_mask
                else:
                    rmask = np.zeros_like(filt_mask)
                    for h in range(n_hotspots):
                        picks = rng.choice(n_samples, size=n_sub, replace=False)
                        rmask[h, picks] = filt_mask[h, picks]
                cov_r, _ = eval_mode(full_l1_per_sample, full_l3_per_sample, full_l5_per_sample, rmask)
                equal_budget[(filt_name, budget, n_sub, "random", rep)] = cov_r

    # ---- Part A3 + B: Per-position profiles ----
    # Direct per-position native L1 hit counts (among passed samples, and among full_admitted)
    # cand_l1_iface: (H, S, L, n_iface) -> min over interface residues -> (H, S, L)
    pos_min_iface_rmsd = cand_l1[:, :, :, interface].min(axis=3)
    pos_stats = {}
    for filt_name, filt_mask in (("geom_only", passed_mask), ("full_admitted", full_rec_pass)):
        n_f = int(filt_mask.sum())
        sub_rmsd = pos_min_iface_rmsd[filt_mask]  # (n_f, L)
        sub_clash = res_clash[filt_mask]  # (n_f, L)
        sub_cont = res_contacts[filt_mask]  # (n_f, L)
        sub_dist = res_min_dist[filt_mask]  # (n_f, L)

        # best_generated_start hit distributions for L1 (<1.5), L3 (<2.5), L5 (<2.5)
        l1_start_hits = np.zeros(length, dtype=np.int64)
        l3_start_hits = np.zeros(max(0, length - 2), dtype=np.int64)
        l5_start_hits = np.zeros(max(0, length - 4), dtype=np.int64)
        if n_f > 0:
            # L1 interface windows
            c1_sub = cand_l1[filt_mask][:, :, interface]  # (n_f, L, n_iface)
            b1_val = c1_sub.min(axis=1)
            b1_arg = c1_sub.argmin(axis=1)
            hit1 = b1_val < 1.5
            if np.any(hit1):
                l1_start_hits = np.bincount(b1_arg[hit1], minlength=length).astype(np.int64)
            if cand_l3 is not None and np.any(cnt_l3 > 0):
                c3_sub = cand_l3[filt_mask][:, :, cnt_l3 > 0]
                b3_val = c3_sub.min(axis=1)
                b3_arg = c3_sub.argmin(axis=1)
                hit3 = b3_val < 2.5
                if np.any(hit3):
                    l3_start_hits = np.bincount(b3_arg[hit3], minlength=length - 2).astype(np.int64)
            if cand_l5 is not None and np.any(cnt_l5 > 0):
                c5_sub = cand_l5[filt_mask][:, :, cnt_l5 > 0]
                b5_val = c5_sub.min(axis=1)
                b5_arg = c5_sub.argmin(axis=1)
                hit5 = b5_val < 2.5
                if np.any(hit5):
                    l5_start_hits = np.bincount(b5_arg[hit5], minlength=length - 4).astype(np.int64)

        pos_stats[filt_name] = {
            "n_samples": n_f,
            "l1_hit_1p5_count": (sub_rmsd < 1.5).sum(axis=0).astype(np.int64).tolist() if n_f else [0] * length,
            "l1_hit_2p0_count": (sub_rmsd < 2.0).sum(axis=0).astype(np.int64).tolist() if n_f else [0] * length,
            "clash_count": sub_clash.sum(axis=0).astype(np.int64).tolist() if n_f else [0] * length,
            "dangling_count": (sub_cont == 0).sum(axis=0).astype(np.int64).tolist() if n_f else [0] * length,
            "contacts_sum": sub_cont.sum(axis=0).astype(np.int64).tolist() if n_f else [0] * length,
            "min_dist_sum": sub_dist.sum(axis=0).astype(np.float64).tolist() if n_f else [0.0] * length,
            "l1_best_start_hits": l1_start_hits.tolist(),
            "l3_best_start_hits": l3_start_hits.tolist(),
            "l5_best_start_hits": l5_start_hits.tolist(),
        }

    # ---- Part B: Fragment-level admission & contact density ----
    # Interior 5mer and interior 3mer clash-free rates (among passed samples)
    int5_clash_free = None
    if length >= 5:
        offs = interior_offsets(length, 5)
        int5_clash_free = float(
            np.mean([(passed_mask & (~res_clash[:, :, o : o + 5].any(axis=2))).sum() for o in offs])
        )
    int3_offs = interior_offsets(length, 3)
    int3_clash_free = float(
        np.mean([(passed_mask & (~res_clash[:, :, o : o + 3].any(axis=2))).sum() for o in int3_offs])
    )

    def contact_agg(mask):
        n_m = int(mask.sum())
        if n_m == 0:
            return {
                "n": 0,
                "unique_contacts_sum": 0.0,
                "per_res_contacts_sum": 0.0,
                "dangling_res_count": 0,
                "any_end_dangling_count": 0,
                "both_ends_contact_count": 0,
                "all_res_contact_count": 0,
            }
        rc = res_contacts[mask]  # (n_m, L)
        fc = frag_unique_contacts[mask]  # (n_m,)
        return {
            "n": n_m,
            "unique_contacts_sum": float(fc.sum()),
            "per_res_contacts_sum": float(rc.sum()),
            "dangling_res_count": int((rc == 0).sum()),
            "any_end_dangling_count": int(((rc[:, 0] == 0) | (rc[:, -1] == 0)).sum()),
            "both_ends_contact_count": int(((rc[:, 0] > 0) & (rc[:, -1] > 0)).sum()),
            "all_res_contact_count": int((rc > 0).all(axis=1).sum()),
        }

    admission = {
        "cohort": cohort,
        "length": length,
        "target": cid,
        "n_hotspots": n_hotspots,
        "n_generated": n_gen,
        "n_geom_passed": n_passed,
        "n_full_admitted": n_full_admitted,
        "n_rec_clash_in_passed": n_passed - n_full_admitted,
        "int5_clash_free_passed": int5_clash_free,
        "int3_clash_free_passed": int3_clash_free,
        "contacts_geom_only": contact_agg(passed_mask),
        "contacts_full_admitted": contact_agg(full_rec_pass),
        "max_verify_diff": max_verify_diff,
        "n_verified": n_verified,
    }

    native_ss_rows = [
        {
            "cohort": cohort,
            "target": cid,
            "native_index": int(r["native_index"]),
            "chain": r["chain"],
            "source_residue": f"{r['source_residue']}{r.get('source_insertion_code', '')}",
            "amino_acid": r["amino_acid"],
            "is_interface": int(bool(interface[i])),
            "dssp_4state": str(pep_ss[i]),
            "dssp_3state": {"H": "Helix", "E": "Strand", "T": "Turn_Coil", "C": "Turn_Coil"}[str(pep_ss[i])],
            "peptide_length": len(native_records),
            "backbone_cyclic": int(bool(peptide_edges[-1])),
        }
        for i, r in enumerate(native_records)
    ]

    return {
        "cohort": cohort,
        "length": length,
        "target": cid,
        "admission": admission,
        "deconfound_5mer": deconfound_5mer,
        "deconfound_3mer": deconfound_3mer,
        "ss_5mer": ss_5mer,
        "ss_3mer": ss_3mer,
        "equal_budget": equal_budget,
        "pos_stats": pos_stats,
        "native_ss_rows": native_ss_rows,
    }


def _agg_cov_across_targets(target_cov_by_rep: dict[int, list[dict]]) -> dict:
    """Aggregate target-mean (±SD across repeats) and pooled micro-average coverage/recall."""
    metrics = [
        ("L1_cov_1p0A", "L1_cov_1p0A_hits", "n_iface"),
        ("L1_cov_1p5A", "L1_cov_1p5A_hits", "n_iface"),
        ("L1_cov_2p0A", "L1_cov_2p0A_hits", "n_iface"),
        ("L3_cov_2p0A", "L3_cov_2p0A_hits", "n_iface"),
        ("L3_cov_2p5A", "L3_cov_2p5A_hits", "n_iface"),
        ("L3_rec_2p5A", "L3_rec_2p5A_hits", "L3_n_iface_win"),
        ("L5_cov_2p0A", "L5_cov_2p0A_hits", "n_iface"),
        ("L5_cov_2p5A", "L5_cov_2p5A_hits", "n_iface"),
        ("L5_rec_2p5A", "L5_rec_2p5A_hits", "L5_n_iface_win"),
    ]
    out = {"n_repeats": len(target_cov_by_rep), "n_targets": len(next(iter(target_cov_by_rep.values())))}
    for name, hit_col, den_col in metrics:
        rep_target_means = []
        rep_pooled = []
        pct_col = f"{name}_pct"
        for rows in target_cov_by_rep.values():
            vals = [r[pct_col] for r in rows if np.isfinite(r[pct_col])]
            if vals:
                rep_target_means.append(float(np.mean(vals)))
                tot_h = sum(r[hit_col] for r in rows)
                tot_d = sum(r[den_col] for r in rows)
                rep_pooled.append(100.0 * tot_h / tot_d if tot_d else np.nan)
        if rep_target_means:
            out[f"{name}_target_mean"] = round(float(np.mean(rep_target_means)), 4)
            out[f"{name}_repeat_sd"] = round(float(np.std(rep_target_means, ddof=0)), 4)
            out[f"{name}_pooled"] = round(float(np.mean(rep_pooled)), 4)
        else:
            out[f"{name}_target_mean"] = ""
            out[f"{name}_repeat_sd"] = ""
            out[f"{name}_pooled"] = ""
    return out


def verify_against_final_csvs(results: list[dict], datasets_cfg: dict, cfg_dir: Path) -> list[dict]:
    """Cross-verify full-fragment geom_only coverage against exported final coverage.csv / window_coverage.csv."""
    checks = []
    grouped = defaultdict(list)
    for res in results:
        grouped[(res["cohort"], res["length"])].append(res)
    for cohort, entries in datasets_cfg.items():
        for entry in entries:
            length = int(entry["length"])
            src_dir = (cfg_dir / entry["input"]).resolve()
            cov_ref = {r["Target"]: r for r in common.read_csv(src_dir / "coverage.csv")}
            wcov_ref = {}
            for r in common.read_csv(src_dir / "window_coverage.csv"):
                wcov_ref[(r["Target"], int(r["Length"]))] = r
            max_l1_err = 0.0
            max_l3_err = 0.0
            max_l5_err = 0.0
            for res in grouped[(cohort, length)]:
                cid = res["target"]
                cov = res["deconfound_3mer"][("geom_only", "full_fragment", 0)]
                max_l1_err = max(max_l1_err, abs(cov["L1_cov_1p5A_pct"] - float(cov_ref[cid]["Coverage_1p5A_pct"])))
                if (cid, 3) in wcov_ref and wcov_ref[(cid, 3)]["Coverage_2p5A_pct"] != "":
                    max_l3_err = max(max_l3_err, abs(cov["L3_cov_2p5A_pct"] - float(wcov_ref[(cid, 3)]["Coverage_2p5A_pct"])))
                if length >= 5 and (cid, 5) in wcov_ref and wcov_ref[(cid, 5)]["Coverage_2p5A_pct"] != "":
                    max_l5_err = max(max_l5_err, abs(cov["L5_cov_2p5A_pct"] - float(wcov_ref[(cid, 5)]["Coverage_2p5A_pct"])))
            if max(max_l1_err, max_l3_err, max_l5_err) > 1e-6:
                raise ValueError(
                    f"Benchmark CSV verification failed for {cohort} {length}mer: "
                    f"L1={max_l1_err}, L3={max_l3_err}, L5={max_l5_err}"
                )
            checks.append({
                "cohort": cohort,
                "length": length,
                "n_targets": len(grouped[(cohort, length)]),
                "max_L1_1p5A_diff_pct": max_l1_err,
                "max_L3_2p5A_diff_pct": max_l3_err,
                "max_L5_2p5A_diff_pct": max_l5_err,
                "max_sample_rmsd_diff_A": max(r["admission"]["max_verify_diff"] for r in grouped[(cohort, length)]),
            })
    return checks


def make_figures(
    out_dir: Path,
    deconf5_rows: list[dict],
    deconf3_rows: list[dict],
    pos_rows: list[dict],
    budget_rows: list[dict],
    admit_rows: list[dict],
    ss_rows: list[dict],
) -> list[str]:
    """Generate clean summary figures in RUNS/results/figures/."""
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    saved = []

    plt.rcParams.update({
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })

    # Fig 1: Deconfounding 5mer (5-8mer) across cyclic & linear
    fig, axes = plt.subplots(2, 3, figsize=(13, 7.2), sharex=True)
    mode_styles = [
        ("full_fragment", "geom_only", "Full fragment (geom)", "#1f77b4", "-o"),
        ("full_fragment", "full_admitted", "Full fragment (geom+no clash)", "#0d3b66", "--s"),
        ("blind_interior_5mer", "geom_only", "Blind interior 5mer (geom)", "#d95f02", "-^"),
        ("blind_random_5mer", "geom_only", "Blind random 5mer (geom)", "#7570b3", ":d"),
        ("blind_interior_5mer", "slice_admitted", "Blind interior 5mer (slice no clash)", "#e7298a", "--v"),
    ]
    metrics = [
        ("L1_cov_1p5A_target_mean", "L1_cov_1p5A_repeat_sd", "L1 Coverage (<1.5 A, %)"),
        ("L3_cov_2p5A_target_mean", "L3_cov_2p5A_repeat_sd", "L3 Coverage (<2.5 A, %)"),
        ("L5_cov_2p5A_target_mean", "L5_cov_2p5A_repeat_sd", "L5 Coverage (<2.5 A, %)"),
    ]
    for r_i, cohort in enumerate(("cyclic", "linear")):
        for c_i, (mcol, sdcol, ylabel) in enumerate(metrics):
            ax = axes[r_i, c_i]
            for mode, filt, label, color, fmt in mode_styles:
                pts = sorted(
                    [r for r in deconf5_rows if r["cohort"] == cohort and r["mode"] == mode and r["filter"] == filt],
                    key=lambda x: x["length"],
                )
                xs = [p["length"] for p in pts]
                ys = [float(p[mcol]) for p in pts]
                es = [float(p[sdcol]) for p in pts]
                ax.errorbar(xs, ys, yerr=es, fmt=fmt, color=color, label=label, capsize=2.5, lw=1.6, ms=5)
            ax.set_title(f"{cohort.capitalize()} — {ylabel}")
            ax.set_xticks([5, 6, 7, 8])
            if r_i == 1:
                ax.set_xlabel("Generated length (aa)")
            if c_i == 0:
                ax.set_ylabel("Target-mean coverage (%)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.01))
    fig.suptitle("Deconfounding Window Count vs Conformational Quality (5-8mer)", y=0.99, fontsize=12)
    fig.tight_layout(rect=[0, 0.06, 1, 0.96])
    p1 = fig_dir / "fig1_deconfound_5mer.png"
    fig.savefig(p1, dpi=180)
    plt.close(fig)
    saved.append(str(p1))

    # Fig 2: Position profiles (L1 hit rate, receptor clash rate, dangling rate, contacts/res)
    fig, axes = plt.subplots(2, 4, figsize=(15, 6.8))
    colors = {3: "#66c2a5", 4: "#8da0cb", 5: "#1f77b4", 6: "#ff7f0e", 7: "#2ca02c", 8: "#d62728"}
    pos_metrics = [
        ("l1_hit_1p5_pct", "Per-pos L1 Hit (<1.5 A, %)"),
        ("clash_pct", "Per-pos Receptor Clash (<1.8 A, %)"),
        ("dangling_pct", "Per-pos Dangling (>5.0 A, %)"),
        ("mean_contacts", "Per-pos Receptor Contacts (<5.0 A)"),
    ]
    for r_i, cohort in enumerate(("cyclic", "linear")):
        for c_i, (col, title) in enumerate(pos_metrics):
            ax = axes[r_i, c_i]
            for L in (3, 4, 5, 6, 7, 8):
                pts = sorted(
                    [r for r in pos_rows if r["cohort"] == cohort and r["length"] == L and r["filter"] == "geom_only"],
                    key=lambda x: x["position_1based"],
                )
                xs = [p["position_1based"] for p in pts]
                ys = [float(p[col]) for p in pts]
                ax.plot(xs, ys, "-o", color=colors[L], label=f"{L}mer", lw=1.5, ms=4)
            ax.set_title(f"{cohort.capitalize()} — {title}")
            ax.set_xticks(range(1, 9))
            if r_i == 1:
                ax.set_xlabel("Generated residue position (1-based)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=6, frameon=False, bbox_to_anchor=(0.5, -0.01))
    fig.suptitle("Per-Position Quality, Receptor Clash, and Contact Profiles (3-8mer, geom-passed pool)", y=0.99, fontsize=12)
    fig.tight_layout(rect=[0, 0.05, 1, 0.96])
    p2 = fig_dir / "fig2_position_profiles.png"
    fig.savefig(p2, dpi=180)
    plt.close(fig)
    saved.append(str(p2))

    # Fig 3: Whole-fragment admission + Equal-residue budget (300 res/hotspot) + 3mer deconfounding
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.0))
    for r_i, cohort in enumerate(("cyclic", "linear")):
        # Col 0: Pass rates vs length
        ax = axes[r_i, 0]
        pts = sorted([r for r in admit_rows if r["cohort"] == cohort], key=lambda x: x["length"])
        xs = [p["length"] for p in pts]
        ax.plot(xs, [float(p["geom_pass_pct"]) for p in pts], "-o", label="Intra-peptide geom pass %", color="#1f77b4")
        ax.plot(xs, [float(p["rec_clash_free_of_passed_pct"]) for p in pts], "--^", label="No receptor clash (of geom-passed) %", color="#ff7f0e")
        ax.plot(xs, [float(p["full_admitted_pct"]) for p in pts], "-s", label="Full fragment admitted % (of gen)", color="#d62728", lw=2)
        pts5 = [p for p in pts if p["length"] >= 5]
        ax.plot([p["length"] for p in pts5], [float(p["int5_clash_free_of_passed_pct"]) for p in pts5], ":d", label="Interior 5mer clash-free (of passed) %", color="#2ca02c")
        ax.set_title(f"{cohort.capitalize()} — Whole-Fragment Admission")
        ax.set_xticks([3, 4, 5, 6, 7, 8])
        ax.set_ylabel("Pass rate (%)")
        if r_i == 1:
            ax.set_xlabel("Generated length (aa)")

        # Col 1: Equal-residue budget (300 res/hotspot, random subsampling) L1 & L3
        ax = axes[r_i, 1]
        for filt, ls, tag in (("geom_only", "-", "geom"), ("full_admitted", "--", "admitted")):
            bpts = sorted(
                [r for r in budget_rows if r["cohort"] == cohort and r["budget_residues"] == 300 and r["sampling"] == "random" and r["filter"] == filt],
                key=lambda x: x["length"],
            )
            bxs = [p["length"] for p in bpts]
            ax.plot(bxs, [float(p["L1_cov_1p5A_target_mean"]) for p in bpts], f"{ls}o", color="#1f77b4", label=f"L1<1.5A ({tag})")
            ax.plot(bxs, [float(p["L3_cov_2p5A_target_mean"]) for p in bpts], f"{ls}s", color="#d95f02", label=f"L3<2.5A ({tag})")
        ax.set_title(f"{cohort.capitalize()} — Equal Budget (300 res/hotspot)")
        ax.set_xticks([3, 4, 5, 6, 7, 8])
        ax.set_ylabel("Target-mean coverage (%)")
        if r_i == 1:
            ax.set_xlabel("Generated length (aa)")

        # Col 2: Blind interior 3mer across 3-8mer
        ax = axes[r_i, 2]
        for mode, filt, lbl, col, fmt in (
            ("full_fragment", "geom_only", "Full frag (geom)", "#1f77b4", "-o"),
            ("full_fragment", "full_admitted", "Full frag (admitted)", "#0d3b66", "--s"),
            ("blind_interior_3mer", "geom_only", "Blind interior 3mer (geom)", "#d95f02", "-^"),
            ("blind_random_3mer", "geom_only", "Blind random 3mer (geom)", "#7570b3", ":d"),
        ):
            d3 = sorted(
                [r for r in deconf3_rows if r["cohort"] == cohort and r["mode"] == mode and r["filter"] == filt],
                key=lambda x: x["length"],
            )
            ax.plot([p["length"] for p in d3], [float(p["L3_cov_2p5A_target_mean"]) for p in d3], fmt, color=col, label=lbl, lw=1.5)
        ax.set_title(f"{cohort.capitalize()} — 3mer Deconfounding (L3 <2.5 A)")
        ax.set_xticks([3, 4, 5, 6, 7, 8])
        ax.set_ylabel("Target-mean L3 coverage (%)")
        if r_i == 1:
            ax.set_xlabel("Generated length (aa)")

    for c_i in range(3):
        axes[0, c_i].legend(fontsize=7.5, frameon=False, loc="best")
    fig.suptitle("Admission Attrition, Equal-Residue Budget, and 3-8mer Single-Window Quality", y=0.99, fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    p3 = fig_dir / "fig3_admission_budget_3mer.png"
    fig.savefig(p3, dpi=180)
    plt.close(fig)
    saved.append(str(p3))

    # Fig 4: Secondary-structure stratification (pooled L1 <1.5 A and L5 <2.5 A recall/cov)
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.0))
    ss_colors = {"Helix": "#e41a1c", "Strand": "#377eb8", "Turn_Coil": "#4daf4a"}
    panels = [
        ("full_fragment", "geom_only", "L1_1p5_pct", "Full frag (geom) — L1 <1.5 A"),
        ("full_fragment", "full_admitted", "L1_1p5_pct", "Full frag (admitted) — L1 <1.5 A"),
        ("blind_interior_5mer", "geom_only", "L5_2p5_cov_pct", "Blind interior 5mer — L5 cov <2.5 A"),
    ]
    for r_i, cohort in enumerate(("cyclic", "linear")):
        for c_i, (mode, filt, col, title) in enumerate(panels):
            ax = axes[r_i, c_i]
            for st in SS_3STATES:
                pts = sorted(
                    [
                        r
                        for r in ss_rows
                        if r["cohort"] == cohort
                        and r["granularity"] == "residue_q3"
                        and r["stratum"] == st
                        and r["mode"] == mode
                        and r["filter"] == filt
                        and r[col] != ""
                    ],
                    key=lambda x: x["length"],
                )
                if not pts:
                    continue
                n_denom = pts[0]["denominator"]
                ax.plot(
                    [p["length"] for p in pts],
                    [float(p[col]) for p in pts],
                    "-o",
                    color=ss_colors[st],
                    label=f"{st} (n={n_denom})",
                    lw=1.7,
                )
            ax.set_title(f"{cohort.capitalize()} — {title}")
            ax.set_xticks([3, 4, 5, 6, 7, 8] if "5mer" not in mode else [5, 6, 7, 8])
            if c_i == 0:
                ax.set_ylabel("Pooled coverage (%)")
            if r_i == 1:
                ax.set_xlabel("Generated length (aa)")
            ax.legend(fontsize=8, frameon=False, loc="best")
    fig.suptitle("Secondary-Structure Stratified Coverage Across Fragment Lengths", y=0.99, fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    p4 = fig_dir / "fig4_ss_stratification.png"
    fig.savefig(p4, dpi=180)
    plt.close(fig)
    saved.append(str(p4))
    return saved


def run_analysis(config_path: Path, workers_override: int | None = None, targets_filter: set[str] | None = None) -> dict:
    started_at = timestamp()
    t0 = perf_counter()
    cfg_dir = config_path.resolve().parent
    cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    if workers_override is not None:
        cfg["workers"] = int(workers_override)
    out_root = (cfg_dir / cfg["output_dir"]).resolve()
    res_dir = out_root / "results"
    res_dir.mkdir(parents=True, exist_ok=True)

    jobs = []
    inventory = {}
    for cohort, entries in cfg["datasets"].items():
        inventory[cohort] = []
        for entry in entries:
            length = int(entry["length"])
            src_dir = (cfg_dir / entry["input"]).resolve()
            npzs = sorted(src_dir.glob("*/complete_rmsd.npz"))
            if targets_filter:
                npzs = [p for p in npzs if p.parent.name in targets_filter]
            inventory[cohort].append({"label": entry["label"], "length": length, "input": str(src_dir), "targets": len(npzs)})
            for npz in npzs:
                jobs.append((cohort, length, npz.parent.name, str(npz), cfg))

    settings_record = {
        "config_path": str(config_path.resolve()),
        "output_dir": str(out_root),
        "workers": int(cfg["workers"]),
        "seed": int(cfg["seed"]),
        "repeats": int(cfg["repeats"]),
        "equal_residue_budgets": cfg["equal_residue_budgets"],
        "receptor_clash_cutoff_A": float(cfg["receptor_clash_cutoff_A"]),
        "receptor_contact_cutoff_A": float(cfg["receptor_contact_cutoff_A"]),
        "python": sys.executable,
        "recorded_at": started_at,
        "inventory": inventory,
        "total_jobs": len(jobs),
    }
    common.write_yaml(out_root / "settings.yaml", settings_record)
    run_state = {
        "status": "running",
        "started_at": started_at,
        "total_jobs": len(jobs),
        "completed_jobs": 0,
    }
    common.write_yaml(out_root / "run.yaml", run_state)

    results = []
    workers = max(1, int(cfg["workers"]))
    try:
        if workers == 1:
            for job in jobs:
                results.append(process_target(job))
                if len(results) % 25 == 0 or len(results) == len(jobs):
                    print(f"[{len(results)}/{len(jobs)}] completed ({perf_counter() - t0:.1f}s)", flush=True)
        else:
            with ProcessPoolExecutor(max_workers=workers) as pool:
                futures = [pool.submit(process_target, job) for job in jobs]
                for fut in as_completed(futures):
                    results.append(fut.result())
                    if len(results) % 40 == 0 or len(results) == len(jobs):
                        run_state["completed_jobs"] = len(results)
                        common.write_yaml(out_root / "run.yaml", run_state)
                        print(f"[{len(results)}/{len(jobs)}] completed ({perf_counter() - t0:.1f}s)", flush=True)

        results.sort(key=lambda r: (r["cohort"], r["length"], r["target"]))

        # Cross-verify against exported final CSVs (when not filtered or always per matched target)
        verify_checks = verify_against_final_csvs(results, cfg["datasets"], cfg_dir)

        # ---- Aggregate outputs ----
        by_cl = defaultdict(list)
        for r in results:
            by_cl[(r["cohort"], r["length"])].append(r)

        # 1. Native SS annotations (deduplicated per cohort+target from length=5 or min length)
        native_ss_rows = []
        seen_ct = set()
        for r in results:
            key = (r["cohort"], r["target"])
            if key not in seen_ct:
                seen_ct.add(key)
                native_ss_rows.extend(r["native_ss_rows"])
        write_csv(res_dir / "native_ss_annotations.csv", native_ss_rows)

        # 2. Deconfound 5mer summary & per-target
        deconf5_summary = []
        deconf5_per_target = []
        for (cohort, length), items in sorted(by_cl.items()):
            if length < 5:
                continue
            keys_mode = sorted({(k[0], k[1]) for k in items[0]["deconfound_5mer"].keys()})
            for filt_name, mode_name in keys_mode:
                by_rep = defaultdict(list)
                for item in items:
                    reps = sorted(k[2] for k in item["deconfound_5mer"] if k[0] == filt_name and k[1] == mode_name)
                    for rep in reps:
                        cov = item["deconfound_5mer"][(filt_name, mode_name, rep)]
                        by_rep[rep].append(cov)
                    # Mean across repeats per target for per_target CSV
                    t_row = {"cohort": cohort, "length": length, "target": item["target"], "filter": filt_name, "mode": mode_name}
                    for col in ("L1_cov_1p5A_pct", "L1_cov_2p0A_pct", "L3_cov_2p5A_pct", "L3_rec_2p5A_pct", "L5_cov_2p5A_pct", "L5_rec_2p5A_pct"):
                        vals = [item["deconfound_5mer"][(filt_name, mode_name, rep)][col] for rep in reps]
                        t_row[col] = round(float(np.mean(vals)), 4) if np.all(np.isfinite(vals)) else ""
                    deconf5_per_target.append(t_row)
                agg = _agg_cov_across_targets(by_rep)
                deconf5_summary.append({"cohort": cohort, "length": length, "filter": filt_name, "mode": mode_name, **agg})
        write_csv(res_dir / "deconfound_5mer_summary.csv", deconf5_summary)
        write_csv(res_dir / "deconfound_5mer_per_target.csv", deconf5_per_target)

        # 3. Deconfound 3mer summary & per-target (3-8mer)
        deconf3_summary = []
        deconf3_per_target = []
        for (cohort, length), items in sorted(by_cl.items()):
            keys_mode = sorted({(k[0], k[1]) for k in items[0]["deconfound_3mer"].keys()})
            for filt_name, mode_name in keys_mode:
                by_rep = defaultdict(list)
                for item in items:
                    reps = sorted(k[2] for k in item["deconfound_3mer"] if k[0] == filt_name and k[1] == mode_name)
                    for rep in reps:
                        by_rep[rep].append(item["deconfound_3mer"][(filt_name, mode_name, rep)])
                    t_row = {"cohort": cohort, "length": length, "target": item["target"], "filter": filt_name, "mode": mode_name}
                    for col in ("L1_cov_1p5A_pct", "L1_cov_2p0A_pct", "L3_cov_2p5A_pct", "L3_rec_2p5A_pct"):
                        vals = [item["deconfound_3mer"][(filt_name, mode_name, rep)][col] for rep in reps]
                        t_row[col] = round(float(np.mean(vals)), 4) if np.all(np.isfinite(vals)) else ""
                    deconf3_per_target.append(t_row)
                agg = _agg_cov_across_targets(by_rep)
                deconf3_summary.append({"cohort": cohort, "length": length, "filter": filt_name, "mode": mode_name, **agg})
        write_csv(res_dir / "deconfound_3mer_summary.csv", deconf3_summary)
        write_csv(res_dir / "deconfound_3mer_per_target.csv", deconf3_per_target)

        # 4. Equal-residue budget summary
        budget_summary = []
        for (cohort, length), items in sorted(by_cl.items()):
            keys_b = sorted({(k[0], k[1], k[2], k[3]) for k in items[0]["equal_budget"].keys()})
            for filt_name, budget, n_sub, sampling in keys_b:
                by_rep = defaultdict(list)
                for item in items:
                    reps = sorted(
                        k[4]
                        for k in item["equal_budget"]
                        if k[0] == filt_name and k[1] == budget and k[2] == n_sub and k[3] == sampling
                    )
                    for rep in reps:
                        by_rep[rep].append(item["equal_budget"][(filt_name, budget, n_sub, sampling, rep)])
                agg = _agg_cov_across_targets(by_rep)
                budget_summary.append({
                    "cohort": cohort,
                    "length": length,
                    "filter": filt_name,
                    "budget_residues": budget,
                    "samples_per_hotspot": n_sub,
                    "actual_residues_per_hotspot": n_sub * length,
                    "sampling": sampling,
                    **agg,
                })
        write_csv(res_dir / "equal_residue_budget_summary.csv", budget_summary)

        # 5. Per-position profiles
        pos_summary = []
        for (cohort, length), items in sorted(by_cl.items()):
            for filt_name in ("geom_only", "full_admitted"):
                tot_samples = sum(it["pos_stats"][filt_name]["n_samples"] for it in items)
                l1_1p5 = np.sum([it["pos_stats"][filt_name]["l1_hit_1p5_count"] for it in items], axis=0)
                l1_2p0 = np.sum([it["pos_stats"][filt_name]["l1_hit_2p0_count"] for it in items], axis=0)
                clash_c = np.sum([it["pos_stats"][filt_name]["clash_count"] for it in items], axis=0)
                dang_c = np.sum([it["pos_stats"][filt_name]["dangling_count"] for it in items], axis=0)
                cont_s = np.sum([it["pos_stats"][filt_name]["contacts_sum"] for it in items], axis=0)
                dist_s = np.sum([it["pos_stats"][filt_name]["min_dist_sum"] for it in items], axis=0)
                b1 = np.sum([it["pos_stats"][filt_name]["l1_best_start_hits"] for it in items], axis=0)
                b3 = np.sum([it["pos_stats"][filt_name]["l3_best_start_hits"] for it in items], axis=0) if length >= 3 else np.zeros(0)
                b5 = np.sum([it["pos_stats"][filt_name]["l5_best_start_hits"] for it in items], axis=0) if length >= 5 else np.zeros(0)
                tot_b1 = int(b1.sum())
                tot_b3 = int(b3.sum()) if len(b3) else 0
                tot_b5 = int(b5.sum()) if len(b5) else 0
                for p in range(length):
                    pos_summary.append({
                        "cohort": cohort,
                        "length": length,
                        "filter": filt_name,
                        "position_1based": p + 1,
                        "is_terminal": int(p == 0 or p == length - 1),
                        "n_samples": tot_samples,
                        "l1_hit_1p5_pct": round(100.0 * l1_1p5[p] / tot_samples, 4) if tot_samples else "",
                        "l1_hit_2p0_pct": round(100.0 * l1_2p0[p] / tot_samples, 4) if tot_samples else "",
                        "clash_pct": round(100.0 * clash_c[p] / tot_samples, 4) if tot_samples else "",
                        "dangling_pct": round(100.0 * dang_c[p] / tot_samples, 4) if tot_samples else "",
                        "mean_contacts": round(float(cont_s[p]) / tot_samples, 4) if tot_samples else "",
                        "mean_min_dist_A": round(float(dist_s[p]) / tot_samples, 4) if tot_samples else "",
                        "l1_best_start_hits": int(b1[p]),
                        "l1_best_start_share_pct": round(100.0 * b1[p] / tot_b1, 4) if tot_b1 else "",
                        "l3_best_start_hits": int(b3[p]) if p < len(b3) else "",
                        "l3_best_start_share_pct": round(100.0 * b3[p] / tot_b3, 4) if (p < len(b3) and tot_b3) else "",
                        "l5_best_start_hits": int(b5[p]) if p < len(b5) else "",
                        "l5_best_start_share_pct": round(100.0 * b5[p] / tot_b5, 4) if (p < len(b5) and tot_b5) else "",
                    })
        write_csv(res_dir / "position_profile_summary.csv", pos_summary)

        # 6. Admission & contact density summary + per-target
        admit_summary = []
        admit_per_target = []
        for (cohort, length), items in sorted(by_cl.items()):
            tot_gen = sum(it["admission"]["n_generated"] for it in items)
            tot_pass = sum(it["admission"]["n_geom_passed"] for it in items)
            tot_adm = sum(it["admission"]["n_full_admitted"] for it in items)
            tot_int5 = sum(it["admission"]["int5_clash_free_passed"] for it in items) if length >= 5 else None
            tot_int3 = sum(it["admission"]["int3_clash_free_passed"] for it in items)

            def summarize_contacts(key):
                n = sum(it["admission"][key]["n"] for it in items)
                if n == 0:
                    return {}
                uc = sum(it["admission"][key]["unique_contacts_sum"] for it in items)
                prc = sum(it["admission"][key]["per_res_contacts_sum"] for it in items)
                dang = sum(it["admission"][key]["dangling_res_count"] for it in items)
                aed = sum(it["admission"][key]["any_end_dangling_count"] for it in items)
                bec = sum(it["admission"][key]["both_ends_contact_count"] for it in items)
                arc = sum(it["admission"][key]["all_res_contact_count"] for it in items)
                return {
                    f"{key}_unique_contacts_per_frag": round(uc / n, 4),
                    f"{key}_unique_contacts_per_res": round(uc / (n * length), 4),
                    f"{key}_mean_per_res_contacts": round(prc / (n * length), 4),
                    f"{key}_dangling_res_pct": round(100.0 * dang / (n * length), 4),
                    f"{key}_any_end_dangling_pct": round(100.0 * aed / n, 4),
                    f"{key}_both_ends_contact_pct": round(100.0 * bec / n, 4),
                    f"{key}_all_res_contact_pct": round(100.0 * arc / n, 4),
                }

            admit_summary.append({
                "cohort": cohort,
                "length": length,
                "n_targets": len(items),
                "n_hotspots": sum(it["admission"]["n_hotspots"] for it in items),
                "n_generated": tot_gen,
                "n_geom_passed": tot_pass,
                "geom_pass_pct": round(100.0 * tot_pass / tot_gen, 4),
                "n_full_admitted": tot_adm,
                "rec_clash_free_of_passed_pct": round(100.0 * tot_adm / tot_pass, 4) if tot_pass else "",
                "rec_clash_rate_of_passed_pct": round(100.0 * (tot_pass - tot_adm) / tot_pass, 4) if tot_pass else "",
                "full_admitted_pct": round(100.0 * tot_adm / tot_gen, 4),
                "int5_clash_free_of_passed_pct": round(100.0 * tot_int5 / tot_pass, 4) if (tot_int5 is not None and tot_pass) else "",
                "int3_clash_free_of_passed_pct": round(100.0 * tot_int3 / tot_pass, 4) if tot_pass else "",
                **summarize_contacts("contacts_geom_only"),
                **summarize_contacts("contacts_full_admitted"),
            })

            for it in items:
                a = it["admission"]
                c_adm = a["contacts_full_admitted"]
                n_a = c_adm["n"]
                admit_per_target.append({
                    "cohort": cohort,
                    "length": length,
                    "target": it["target"],
                    "n_hotspots": a["n_hotspots"],
                    "n_generated": a["n_generated"],
                    "geom_pass_pct": round(100.0 * a["n_geom_passed"] / a["n_generated"], 4),
                    "rec_clash_free_of_passed_pct": round(100.0 * a["n_full_admitted"] / a["n_geom_passed"], 4) if a["n_geom_passed"] else "",
                    "full_admitted_pct": round(100.0 * a["n_full_admitted"] / a["n_generated"], 4),
                    "admitted_unique_contacts_per_res": round(c_adm["unique_contacts_sum"] / (n_a * length), 4) if n_a else "",
                    "admitted_dangling_res_pct": round(100.0 * c_adm["dangling_res_count"] / (n_a * length), 4) if n_a else "",
                })
        write_csv(res_dir / "admission_and_contact_summary.csv", admit_summary)
        write_csv(res_dir / "admission_and_contact_per_target.csv", admit_per_target)

        # 7. Secondary-structure stratified summary (residue Q3, residue 4-state, L3 windows, L5 windows)
        ss_summary = []
        for (cohort, length), items in sorted(by_cl.items()):
            # Collect (source_dict_name, filter, mode)
            mode_specs = [
                ("ss_3mer", "geom_only", "full_fragment"),
                ("ss_3mer", "full_admitted", "full_fragment"),
                ("ss_3mer", "geom_only", "blind_interior_3mer"),
                ("ss_3mer", "full_admitted", "blind_interior_3mer"),
                ("ss_3mer", "geom_only", "blind_random_3mer"),
            ]
            if length >= 5:
                mode_specs.extend([
                    ("ss_5mer", "geom_only", "blind_interior_5mer"),
                    ("ss_5mer", "full_admitted", "blind_interior_5mer"),
                    ("ss_5mer", "geom_only", "blind_random_5mer"),
                    ("ss_5mer", "full_admitted", "blind_random_5mer"),
                ])
            for src_key, filt_name, mode_name in mode_specs:
                # Average hit counts across repeats first per target, then pool across targets
                reps = sorted(k[2] for k in items[0][src_key] if k[0] == filt_name and k[1] == mode_name)
                if not reps:
                    continue
                # Residue Q3
                for st in SS_3STATES:
                    denom = sum(it[src_key][(filt_name, mode_name, reps[0])]["res3"][st]["n"] for it in items)
                    n_t = sum(1 for it in items if it[src_key][(filt_name, mode_name, reps[0])]["res3"][st]["n"] > 0)
                    h15 = float(np.mean([sum(it[src_key][(filt_name, mode_name, r)]["res3"][st]["L1_1p5_hits"] for it in items) for r in reps]))
                    h20 = float(np.mean([sum(it[src_key][(filt_name, mode_name, r)]["res3"][st]["L1_2p0_hits"] for it in items) for r in reps]))
                    h3c = float(np.mean([sum(it[src_key][(filt_name, mode_name, r)]["res3"][st]["L3_2p5_cov_hits"] for it in items) for r in reps]))
                    h5c = float(np.mean([sum(it[src_key][(filt_name, mode_name, r)]["res3"][st]["L5_2p5_cov_hits"] for it in items) for r in reps]))
                    has_l5 = length >= 5 and "3mer" not in mode_name
                    ss_summary.append({
                        "cohort": cohort,
                        "length": length,
                        "filter": filt_name,
                        "mode": mode_name,
                        "granularity": "residue_q3",
                        "stratum": st,
                        "n_targets": n_t,
                        "denominator": denom,
                        "L1_1p5_pct": round(100.0 * h15 / denom, 4) if denom else "",
                        "L1_2p0_pct": round(100.0 * h20 / denom, 4) if denom else "",
                        "L3_2p5_cov_pct": round(100.0 * h3c / denom, 4) if denom else "",
                        "L5_2p5_cov_pct": round(100.0 * h5c / denom, 4) if (denom and has_l5) else "",
                        "win_rec_2p0_pct": "",
                        "win_rec_2p5_pct": "",
                    })
                # Residue 4-state
                for st in SS_4STATES:
                    denom = sum(it[src_key][(filt_name, mode_name, reps[0])]["res4"][st]["n"] for it in items)
                    n_t = sum(1 for it in items if it[src_key][(filt_name, mode_name, reps[0])]["res4"][st]["n"] > 0)
                    h15 = float(np.mean([sum(it[src_key][(filt_name, mode_name, r)]["res4"][st]["L1_1p5_hits"] for it in items) for r in reps]))
                    h20 = float(np.mean([sum(it[src_key][(filt_name, mode_name, r)]["res4"][st]["L1_2p0_hits"] for it in items) for r in reps]))
                    ss_summary.append({
                        "cohort": cohort,
                        "length": length,
                        "filter": filt_name,
                        "mode": mode_name,
                        "granularity": "residue_4state",
                        "stratum": st,
                        "n_targets": n_t,
                        "denominator": denom,
                        "L1_1p5_pct": round(100.0 * h15 / denom, 4) if denom else "",
                        "L1_2p0_pct": round(100.0 * h20 / denom, 4) if denom else "",
                        "L3_2p5_cov_pct": "",
                        "L5_2p5_cov_pct": "",
                        "win_rec_2p0_pct": "",
                        "win_rec_2p5_pct": "",
                    })
                # Window L3 and L5 recall
                for gname, wkey, enabled in (
                    ("window_L3", "win3", True),
                    ("window_L5", "win5", length >= 5 and "3mer" not in mode_name),
                ):
                    if not enabled:
                        continue
                    for st in SS_3STATES:
                        denom = sum(it[src_key][(filt_name, mode_name, reps[0])][wkey][st]["n"] for it in items)
                        n_t = sum(1 for it in items if it[src_key][(filt_name, mode_name, reps[0])][wkey][st]["n"] > 0)
                        hr20 = float(np.mean([sum(it[src_key][(filt_name, mode_name, r)][wkey][st]["rec_2p0_hits"] for it in items) for r in reps]))
                        hr25 = float(np.mean([sum(it[src_key][(filt_name, mode_name, r)][wkey][st]["rec_2p5_hits"] for it in items) for r in reps]))
                        ss_summary.append({
                            "cohort": cohort,
                            "length": length,
                            "filter": filt_name,
                            "mode": mode_name,
                            "granularity": gname,
                            "stratum": st,
                            "n_targets": n_t,
                            "denominator": denom,
                            "L1_1p5_pct": "",
                            "L1_2p0_pct": "",
                            "L3_2p5_cov_pct": "",
                            "L5_2p5_cov_pct": "",
                            "win_rec_2p0_pct": round(100.0 * hr20 / denom, 4) if denom else "",
                            "win_rec_2p5_pct": round(100.0 * hr25 / denom, 4) if denom else "",
                        })
        write_csv(res_dir / "ss_stratified_summary.csv", ss_summary)

        figures = make_figures(res_dir, deconf5_summary, deconf3_summary, pos_summary, budget_summary, admit_summary, ss_summary)

        elapsed = perf_counter() - t0
        summary_payload = {
            "completed_at": timestamp(),
            "elapsed_seconds": round(elapsed, 2),
            "verification": verify_checks,
            "figures": figures,
            "row_counts": {
                "deconfound_5mer_summary": len(deconf5_summary),
                "deconfound_3mer_summary": len(deconf3_summary),
                "equal_residue_budget_summary": len(budget_summary),
                "position_profile_summary": len(pos_summary),
                "admission_and_contact_summary": len(admit_summary),
                "ss_stratified_summary": len(ss_summary),
                "native_ss_annotations": len(native_ss_rows),
            },
        }
        (res_dir / "summary.json").write_text(json.dumps(summary_payload, indent=2, ensure_ascii=False), encoding="utf-8")
        run_state.update(
            status="complete",
            completed_jobs=len(results),
            finished_at=timestamp(),
            elapsed_seconds=round(elapsed, 2),
            verification_passed=True,
        )
        common.write_yaml(out_root / "run.yaml", run_state)
        print(f"Done in {elapsed:.1f}s -> {res_dir}", flush=True)
        return summary_payload
    except Exception as error:
        run_state.update(status="failed", finished_at=timestamp(), error=str(error))
        common.write_yaml(out_root / "run.yaml", run_state)
        raise


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=HERE / "config.yaml")
    parser.add_argument("--workers", type=int, default=None)
    parser.add_argument("--targets", type=str, default=None, help="Comma-separated target subset for quick testing")
    args = parser.parse_args()
    targets = {t.strip() for t in args.targets.split(",") if t.strip()} if args.targets else None
    run_analysis(args.config, workers_override=args.workers, targets_filter=targets)


if __name__ == "__main__":
    main()
