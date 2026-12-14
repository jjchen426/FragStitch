# Experiment: 20261212_streamlined_v3_14target_10k_benchmark | Date: 2026-12-13 | Engine: c25ccb4
# Purpose: Shared downstream ProteinMPNN/AF3 verification, canonical receptor templates, and geometry helpers.
#!/usr/bin/env python3
"""Stage 4 Downstream Designability Verification for streamlined fragment_stitch_v3 (v5)
across all 14 DEV14 targets (strict H5) using the exact Stage 4B protocol:
  - Selection: zero-parameter symmetric Top-3 (is_core=True & Rama H/E, ranked by cluster_size)
    with fallback to non-H/E core clusters only if <3 H/E core clusters exist (flagged explicitly).
  - Inverse folding (8x RTX 4090): LigandMPNN (10 seq, sidechain=1, T=0.1, omit Cys) +
    RFD4-IF (tsr_k=2.0, medium/flat, 14 reps -> first 10 Cys-free) -> Hybrid 5+5 = LM[:5] + RF[:5].
  - Structure prediction (8x RTX 4090): 15-model AF3 (seeds [42,43,44] x 5 samples),
    read-only reuse from runs/shared/af3/ + new runs under <out>/af3_predictions/.
  - Evaluation: primary model by AF3 ranking_score, 4-backbone-atom receptor Kabsch alignment,
    strict Hit (full_070, pLDDT>70, ipTM>0.70, bbRMSD<2.5 A), Hit_60 (+ max |dphi|,|dpsi|<60 deg),
    dual_novel_Hit60 (design & refolded NN >= 2.5 A vs complete Direct 100H valid pool),
    and 1-rep refolded final-state deduplication (<2.5 A).

Outputs strictly 3 core CSVs + 1 summary JSON + REPORT.md:
  - v5_representatives.csv
  - v5_af3_predictions.csv
  - v5_tier_summary.csv
  - summary.json
  - REPORT.md
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

_PHASE = ""
if "--phase" in sys.argv:
    _i = sys.argv.index("--phase")
    _PHASE = sys.argv[_i + 1] if _i + 1 < len(sys.argv) else ""
if _PHASE in ("select", "evaluate"):
    os.environ["CUDA_VISIBLE_DEVICES"] = ""

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import gemmi
import numpy as np
from scipy.spatial import cKDTree
import yaml

REPO = Path(__file__).resolve().parents[3]
ENGINE_DIR = REPO / "engine"
BENCHMARK_DIR = REPO / "benchmark"
sys.path.insert(0, str(ENGINE_DIR / "src"))
sys.path.insert(0, str(BENCHMARK_DIR))

from fragment_stitch_v3.chemistry import sequence_constraints
from fragment_stitch_v3.common import git_version, read_json, write_json
from fragment_stitch_v3.config import load_config
from fragment_stitch_v3.evaluate import af3 as v3_af3
from fragment_stitch_v3.geometry import (
    backbone_nonbonded_pairs,
    check_covalent_window,
    cluster_poses,
    evaluate_interface,
    kabsch_align,
    measure_backbone_axes,
    vdw_clash_count,
)
from fragment_stitch_v3.pool import SourceLibrary, load_pool
from fragment_stitch_v3.stitch.closure import inherited_cis_mask
from fragment_stitch_v3.structures import AA1, AA3, BACKBONE, read_structure, receptor_arrays, resolve_epitope, write_complex_pdb

RUNS_FS = REPO / "runs/2026-12"
S2C_DIRECT = RUNS_FS / "20261211_decoupled_backbone_evaluation_and_calibration/20261211_stage2c_source_anchored_closure_cpu/derived_pools/direct_100h"
DIRECT5 = RUNS_FS / "20261211_decoupled_backbone_evaluation_and_calibration/20261212_direct5_100h_gpu/pools"
STAGE4B_SUMMARY = RUNS_FS / "20261211_decoupled_backbone_evaluation_and_calibration/20261212_stage4b_production_ranking_and_designers/stage4b_summary.json"
SHARED_AF3 = REPO / "runs/shared/af3"
SHARED_ASSETS = REPO / "runs/shared/af3_inputs/assets"
DPEP_AF3_JSON = Path("/home/junjiechen/work/Dpep_benchmark/01_structure_prediction/models/af2_vs_af3/outputs/full/af3_official/target_native_peptide")
MSA_6DEI_JSON = SHARED_ASSETS / "6dei/6dei_target_data.json"
MACHINE_JSON = REPO / "configs/machine.json"

LMPNN_PYTHON = "/home/junjiechen/miniforge3/envs/ligandmpnn/bin/python"
LMPNN_SCRIPT = "/home/junjiechen/install/LigandMPNN/run-no-pdb.py"
LMPNN_CKPT = "/home/junjiechen/install/LigandMPNN/model_params/ligandmpnn_v_32_020_25.pt"
RFD4_RUN_SH = "/home/junjiechen/install/RFdiffusion4-proteina/run.sh"
RFD4_CKPT = "/home/junjiechen/install/RFdiffusion4-proteina/.cache/huggingface/hub/models--nvidia--RFD4-Proteina/snapshots/a06e2509c7033b010fc43614e9fd840303588502"

DEV14 = [
    ("5gu4", 6), ("5i7z", 7), ("2xcb", 8), ("3obq", 9), ("4m5s", 10), ("1rxz", 11),
    ("2cch", 12), ("4uqy", 13), ("5ei3", 14), ("2vzg", 15), ("4iga", 16), ("6dei", 17), ("3plu", 18), ("2cny", 19),
]
VALID_AA20 = set("ACDEFGHIKLMNPQRSTVWY")
AF3_GRID = [(seed, sample) for seed in (42, 43, 44) for sample in range(5)]


def _dihedral_deg(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    b1 = b1 / (np.linalg.norm(b1) + 1e-12)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))


def rama_angles(bb: np.ndarray) -> np.ndarray:
    """Return (L-2, 2) interior (phi, psi) angles in degrees."""
    L = len(bb)
    if L < 3:
        return np.empty((0, 2), dtype=np.float64)
    out = np.empty((L - 2, 2), dtype=np.float64)
    for i in range(1, L - 1):
        phi = _dihedral_deg(bb[i - 1, 2], bb[i, 0], bb[i, 1], bb[i, 2])
        psi = _dihedral_deg(bb[i, 0], bb[i, 1], bb[i, 2], bb[i + 1, 0])
        out[i - 1] = (phi, psi)
    return out


def classify_ss_rama(bb: np.ndarray) -> str:
    """Exact Stage 4B Ramachandran H/E/C classification."""
    ang = rama_angles(bb)
    if len(ang) == 0:
        return "C"
    phi, psi = ang[:, 0], ang[:, 1]
    is_h = (phi >= -100.0) & (phi <= -30.0) & (psi >= -70.0) & (psi <= -10.0)
    is_e = (phi >= -180.0) & (phi <= -70.0) & ((psi >= 80.0) | (psi <= -150.0))
    fh, fe = float(is_h.mean()), float(is_e.mean())
    if fh >= 0.45 and fh >= fe:
        return "H"
    if fe >= 0.45 and fe > fh:
        return "E"
    return "C"


def max_dtorsion_deg(des_bb: np.ndarray, pred_bb: np.ndarray) -> float:
    a = rama_angles(des_bb)
    b = rama_angles(pred_bb)
    if len(a) == 0:
        return 0.0
    diff = np.abs((a - b + 180.0) % 360.0 - 180.0)
    return float(diff.max())


def length_bucket(L: int) -> str:
    if L <= 9:
        return "L6-9"
    if L <= 11:
        return "L10-11"
    if L <= 14:
        return "L12-14"
    if L <= 18:
        return "L15-18"
    return "L19"


EXP_DIR = Path(__file__).resolve().parent
NEW14_MANIFEST = EXP_DIR / "new14_manifest.json"


def load_panel_targets(panel: str) -> list[tuple[str, int]]:
    if panel == "dev14":
        return list(DEV14)
    if panel == "new14":
        man = json.loads(NEW14_MANIFEST.read_text())
        return [(t["pdb"], int(t["length"])) for t in sorted(man["targets"], key=lambda x: (x["length"], x["pdb"]))]
    raise ValueError(f"Unknown panel: {panel}")


def load_direct_valid(pdb: str, panel: str = "dev14") -> np.ndarray:
    if panel == "dev14":
        p9 = S2C_DIRECT / f"{pdb}_h5/stage2c_three_col.npz"
        p5 = DIRECT5 / pdb / "stage2c_three_col.npz"
        with np.load(p9 if p9.is_file() else p5, allow_pickle=False) as z:
            xyz = np.asarray(z["agu_xyz"], float)
            return xyz[np.asarray(z["agu_valid_h5"], bool)]
    p_new = RUNS_FS / f"20261212_streamlined_v3_14target_10k_benchmark/20261213_new14_1211_baseline/direct/{pdb}_h5/stage2c_eval.npz"
    if p_new.is_file():
        with np.load(p_new, allow_pickle=False) as z:
            xyz = np.asarray(z["agu_xyz"], float)
            return xyz[np.asarray(z["agu_valid_h5"], bool)]
    return np.empty((0, 0, 4, 3), dtype=np.float64)


def min_bb_rmsd(query_bb: np.ndarray, ref_bbs: np.ndarray) -> float:
    if len(ref_bbs) == 0:
        return 99.0
    diff = ref_bbs - query_bb[None, :, :, :]
    rmsds = np.sqrt(np.mean(np.sum(diff * diff, axis=-1), axis=(-2, -1)))
    return float(rmsds.min())


def load_canonical_template_14(pdb: str) -> dict:
    src = MSA_6DEI_JSON if pdb == "6dei" else (DPEP_AF3_JSON / pdb / f"{pdb}_data.json")
    doc = v3_af3.expanded_input(src)
    prot = dict(doc["sequences"][0]["protein"])
    prot["id"] = "A"
    prot.setdefault("modifications", [])
    tmpl = {
        "name": pdb,
        "dialect": doc.get("dialect", "alphafold3"),
        "version": doc.get("version", 4),
        "modelSeeds": [42, 43, 44],
        "sequences": [{"protein": prot}],
    }
    v3_af3._validate_receptor(tmpl)
    return tmpl


_RESIDUE_HEAVY_TMPL: dict[str, list[tuple[str, str, np.ndarray]]] = {}


def _complete_missing_heavy_atoms(resname: str, obs_atoms: list[tuple[str, str, object]]) -> list[tuple[str, str, object]]:
    """Fill missing crystal distal sidechain heavy atoms via Kabsch-aligned ideal geometry for RFD4-IF."""
    obs_map = {an: (el, np.asarray(xyz, dtype=np.float64)) for an, el, xyz in obs_atoms}
    if resname not in _RESIDUE_HEAVY_TMPL:
        from biotite.structure import info as binfo
        tmpl = binfo.residue(resname)
        t_heavy = tmpl[(~np.isin(tmpl.element, ["H", "D"])) & (tmpl.atom_name != "OXT")]
        _RESIDUE_HEAVY_TMPL[resname] = [(str(a.atom_name), str(a.element), np.asarray(a.coord, dtype=np.float64)) for a in t_heavy]
    t_list = _RESIDUE_HEAVY_TMPL[resname]
    missing = [a for a in t_list if a[0] not in obs_map]
    if not missing:
        return obs_atoms
    shared = [a for a in t_list if a[0] in obs_map]
    P = np.asarray([a[2] for a in shared], dtype=np.float64)
    Q = np.asarray([obs_map[a[0]][1] for a in shared], dtype=np.float64)
    pc, qc = P - P.mean(0), Q - Q.mean(0)
    U, _, Vt = np.linalg.svd(pc.T @ qc)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1] *= -1
        R = Vt.T @ U.T
    t = Q.mean(0) - P.mean(0) @ R.T
    out = list(obs_atoms)
    for aname, elem, coord in missing:
        out.append((aname, elem, (coord @ R.T + t).tolist()))
    return out


def export_pdb_and_cif(receptor: dict, bb: np.ndarray, seq: str, pdb_path: Path, cif_path: Path) -> tuple[list[str], dict[str, str]]:
    """Exact Stage 4B PDB (LigandMPNN) + mmCIF (RFD4-IF) exporter with full entities and zero atom37 NaN."""
    residues = receptor["residues"]
    atoms = receptor["atoms"]

    def res_atoms(idx: int, r: dict):
        if "atoms" in r:
            return [atoms[k] for k in r["atoms"].values()]
        return [a for a in atoms if int(a["residue"]) == idx]

    segments: list[list[int]] = []
    cur: list[int] = []
    prev_c = None
    for idx, r in enumerate(residues):
        ra = {a["name"]: np.asarray(a["xyz"], dtype=np.float64) for a in res_atoms(idx, r)}
        if cur and prev_c is not None and "N" in ra and float(np.linalg.norm(prev_c - ra["N"])) > 2.2:
            segments.append(cur)
            cur = []
        cur.append(idx)
        prev_c = ra.get("C")
    if cur:
        segments.append(cur)

    rec_chain_names = ["A"] + [chr(ord("C") + k) for k in range(len(segments) - 1)]
    rec_chain_seqs: dict[str, str] = {}

    def _build(*, for_rfd4_if: bool) -> gemmi.Structure:
        model = gemmi.Model("1")

        def add_res(chain: gemmi.Chain, num: int, resname: str, atom_tuples):
            res = gemmi.Residue()
            res.name = resname
            res.seqid = gemmi.SeqId(num, " ")
            res.het_flag = "A"
            res.subchain = chain.name
            res.entity_type = gemmi.EntityType.Polymer
            for aname, elem, xyz in atom_tuples:
                a = gemmi.Atom()
                a.name = aname
                a.element = gemmi.Element(elem)
                a.pos = gemmi.Position(float(xyz[0]), float(xyz[1]), float(xyz[2]))
                a.occ = 1.0
                a.b_iso = 20.0
                res.add_atom(a)
            chain.add_residue(res)

        for cname, seg in zip(rec_chain_names, segments):
            ch = gemmi.Chain(cname)
            s_chars = []
            for num, ri in enumerate(seg, 1):
                r = residues[ri]
                s_chars.append(AA1[r["name"]])
                alist = [(a["name"], a["element"], a["xyz"]) for a in res_atoms(ri, r) if a["element"] not in ("H", "D")]
                if for_rfd4_if:
                    alist = _complete_missing_heavy_atoms(r["name"], alist)
                add_res(ch, num, r["name"], alist)
            rec_chain_seqs[cname] = "".join(s_chars)
            model.add_chain(ch)

        pep_ch = gemmi.Chain("B")
        seq_pep = ("G" * len(bb)) if for_rfd4_if else (seq if (len(seq) == len(bb) and set(seq).issubset(VALID_AA20)) else ("A" * len(bb)))
        for num, (aa, pts) in enumerate(zip(seq_pep, bb, strict=True), 1):
            add_res(pep_ch, num, AA3[aa], [(an, an[0], pt) for an, pt in zip(BACKBONE, pts, strict=True)])
        model.add_chain(pep_ch)

        st = gemmi.Structure()
        st.name = pdb_path.stem
        st.add_model(model)
        st.setup_entities()
        for ch in st[0]:
            st.get_entity_of(ch.whole()).full_sequence = [r.name for r in ch]
        for ei, ent in enumerate(st.entities, 1):
            ent.name = str(ei)
        st.assign_label_seq_id()
        return st

    pdb_path.parent.mkdir(parents=True, exist_ok=True)
    _build(for_rfd4_if=False).write_pdb(str(pdb_path))
    cif_path.parent.mkdir(parents=True, exist_ok=True)
    _build(for_rfd4_if=True).make_mmcif_document().write_file(str(cif_path))
    return rec_chain_names, rec_chain_seqs


def run_select(bench_dir: Path, out_dir: Path, seeds: list[int], top_k: int, panel: str = "dev14", arm: str = "v5") -> dict:
    t0 = time.perf_counter()
    meta_dir = out_dir / "_work_meta"
    struct_dir = out_dir / "structures"
    meta_dir.mkdir(parents=True, exist_ok=True)
    struct_dir.mkdir(parents=True, exist_ok=True)

    reps = []
    coords_map = {}

    panel_targets = load_panel_targets(panel)
    for pdb, L in panel_targets:
        tid = f"{pdb}_h5"
        prep_root = bench_dir / "prepared" / tid
        sources = SourceLibrary.load(prep_root / "prepare/sources.npz") if arm == "v5" else None
        pdoc = read_json(prep_root / "prepare/receptor.json")
        spec = read_json(prep_root / "task_spec.json")
        receptor = pdoc["receptor"]
        rec_xyz, rec_rad, rec_ids = receptor_arrays(receptor)
        rec_tree = cKDTree(rec_xyz)
        rec_rmax = float(rec_rad.max(initial=0.0))
        epi_h5 = set(resolve_epitope(receptor, spec.get("h5_hotspots") or spec["hotspots"]))
        cfg = read_json(bench_dir / f"runs/seed_{seeds[0]}" / tid / "settings.json") if arm == "v5" else load_config()
        physics = cfg["physics"]
        frac = float(physics["vdw_fraction"])
        bb_radii = np.tile([physics["element_radii"][e] for e in ("N", "C", "C", "O")], L)
        intra_pairs = backbone_nonbonded_pairs(L, cyclic=False)
        d_valid = load_direct_valid(pdb, panel=panel)

        # Pool valid refined records across seeds, deduplicating identical coordinates with provenance
        uniq = []
        seen = {}
        if arm == "1211":
            for seed in seeds:
                p_npz = bench_dir / f"runs/seed_{seed}" / tid / "stage2c_eval.npz"
                if not p_npz.is_file():
                    continue
                with np.load(p_npz, allow_pickle=False) as z:
                    xyz_all = np.asarray(z["agu_xyz"], dtype=np.float64)
                    val_m = np.asarray(z["agu_valid_h5"], dtype=bool)
                    cor_m = np.asarray(z["agu_core_h5"], dtype=bool)
                for ci in np.flatnonzero(val_m):
                    bb = xyz_all[int(ci)]
                    is_core = bool(cor_m[int(ci)])
                    k = (np.ascontiguousarray(bb, dtype=np.float64) + 0.0).tobytes()
                    if k not in seen:
                        seen[k] = len(uniq)
                        uniq.append({
                            "xyz": bb, "is_core": is_core, "seed": seed, "cand_idx": int(ci),
                            "src_disp_A": 0.0, "raw_sequence": "A" * L,
                            "epitope_contact_frac": 0.0, "max_disjoint_epi_pairs": 0,
                            "seeds_set": {seed}, "sources_set": set(),
                            "n_overlap": 0, "n_direct": 0,
                        })
                    else:
                        u = uniq[seen[k]]
                        u["seeds_set"].add(seed)
                        if is_core:
                            u["is_core"] = True
        else:
            for seed in seeds:
                pool = load_pool(bench_dir / f"runs/seed_{seed}" / tid / "refine/pool.npz", sources)
                for ci, rec in enumerate(pool):
                    bb = rec.xyz
                    if not np.isfinite(bb).all():
                        continue
                    flat = bb.reshape(-1, 3)
                    if vdw_clash_count(flat, bb_radii, vdw_fraction=frac, pairs=intra_pairs):
                        continue
                    if len(rec_rad):
                        hits = rec_tree.query_ball_point(flat, np.nextafter(frac * (bb_radii + rec_rmax), np.inf))
                        f = np.repeat(np.arange(len(flat)), [len(h) for h in hits])
                        s = np.asarray([j for h in hits for j in h], dtype=int)
                        if len(f) and vdw_clash_count(flat, bb_radii, vdw_fraction=frac, pairs=(f, s),
                                                      other_xyz=rec_xyz, other_radii=rec_rad):
                            continue
                    axes = measure_backbone_axes(bb, physics)
                    cis = inherited_cis_mask(rec, sources, physics)
                    if not check_covalent_window(axes, physics["outer_window"], cis_mask=cis)["ok"]:
                        continue
                    if not sequence_constraints(bb, rec_xyz, rec_rad, physics, env_tree=rec_tree)["feasible"]:
                        continue
                    ir = evaluate_interface(bb, rec_xyz, rec_ids, epi_h5, cfg["refine"], receptor_tree=rec_tree)
                    if not ir["interface_ok"]:
                        continue
                    is_core = bool(check_covalent_window(axes, physics["core_window"], cis_mask=cis)["ok"])
                    src_disp = float(np.linalg.norm(bb - sources.xyz[rec.owners], axis=-1).max())
                    src_ids = tuple(sorted({str(sources.metadata[int(sources.source_of[int(o)])]["source_id"]) for o in rec.owners}))
                    raw_seq = "".join(str(sources.names[int(o)]) for o in rec.owners)
                    if len(raw_seq) != L or not set(raw_seq).issubset(VALID_AA20):
                        raw_seq = "A" * L
                    k = (np.ascontiguousarray(bb, dtype=np.float64) + 0.0).tobytes()
                    if k not in seen:
                        seen[k] = len(uniq)
                        uniq.append({
                            "xyz": bb, "is_core": is_core, "seed": seed, "cand_idx": ci,
                            "src_disp_A": src_disp, "raw_sequence": raw_seq,
                            "epitope_contact_frac": float(ir["epitope_contact_frac"]),
                            "max_disjoint_epi_pairs": int(ir["max_disjoint_epi_pairs"]),
                            "seeds_set": {seed}, "sources_set": set(src_ids),
                            "n_overlap": sum(1 for j in rec.joins if j["kind"] == "overlap"),
                            "n_direct": sum(1 for j in rec.joins if j["kind"] == "direct"),
                        })
                    else:
                        u = uniq[seen[k]]
                        u["seeds_set"].add(seed)
                        u["sources_set"].update(src_ids)
                        if is_core:
                            u["is_core"] = True

        if not uniq:
            print(f"  [SELECT] {pdb} L={L}: 0 valid records!", flush=True)
            continue

        coords = np.asarray([u["xyz"] for u in uniq], dtype=np.float64)
        cl = cluster_poses(coords, 2.5)
        by_cid = defaultdict(list)
        for idx, cid in enumerate(cl.labels):
            by_cid[int(cid)].append(idx)

        clusters = []
        for cid in range(cl.n_clusters):
            members = by_cid[cid]
            core_m = [m for m in members if uniq[m]["is_core"]]
            pool_m = core_m if core_m else members
            # Pick medoid among core members (deterministic tie-break)
            if len(pool_m) == 1:
                rep_i = pool_m[0]
            else:
                sub = coords[pool_m]
                mean_c = sub.mean(axis=0)
                d2 = np.mean(np.sum((sub - mean_c[None]) ** 2, axis=-1), axis=(-2, -1))
                rep_i = pool_m[int(np.argmin(d2))]
            r = dict(uniq[rep_i])
            r["cluster_id"] = cid
            r["cluster_size"] = len(members)
            r["n_distinct_seeds"] = len({s for m in members for s in uniq[m]["seeds_set"]})
            r["n_distinct_sources"] = len({s for m in members for s in uniq[m]["sources_set"]})
            r["ss_class"] = classify_ss_rama(r["xyz"])
            r.pop("seeds_set", None)
            r.pop("sources_set", None)
            clusters.append(r)

        qual_he = [c for c in clusters if c["is_core"] and c["ss_class"] in ("H", "E")]
        chosen = sorted(qual_he, key=lambda c: (-c["cluster_size"], c["cluster_id"]))[:top_k]
        # Note: strict Stage 4B rule keeps ONLY is_core & H/E without backfilling C, so comparisons are 100% symmetric!
        prefix = "s1211" if arm == "1211" else "v5"
        for rank_i, c in enumerate(chosen, 1):
            rid = f"{prefix}_{pdb}_h5_r{rank_i}"
            pdb_p = struct_dir / f"{rid}.pdb"
            cif_p = struct_dir / f"{rid}.cif"
            rchains, rseqs = export_pdb_and_cif(receptor, c["xyz"], c["raw_sequence"], pdb_p, cif_p)
            nn_d = min_bb_rmsd(c["xyz"], d_valid) if len(d_valid) else -1.0
            coords_map[rid] = np.asarray(c["xyz"], dtype=np.float64)
            reps.append({
                "rep_id": rid, "pdb": pdb, "length": L, "length_bucket": length_bucket(L),
                "rank": rank_i, "seed": c["seed"], "cand_idx": c["cand_idx"],
                "cluster_id": c["cluster_id"], "cluster_size": c["cluster_size"],
                "n_distinct_seeds": c["n_distinct_seeds"], "n_distinct_sources": c["n_distinct_sources"],
                "n_all_clusters": len(clusters), "n_qual_he_clusters": len(qual_he),
                "is_core": True, "ss_class": c["ss_class"],
                "n_overlap": c["n_overlap"], "n_direct": c["n_direct"],
                "epitope_contact_frac": round(c["epitope_contact_frac"], 4),
                "src_disp_A": round(c["src_disp_A"], 4),
                "design_nn_to_direct_A": round(nn_d, 4) if nn_d >= 0 else "",
                "design_novel_vs_direct": bool(nn_d >= 2.5) if nn_d >= 0 else False,
                "raw_sequence": c["raw_sequence"],
                "pdb_path": str(pdb_p), "cif_path": str(cif_p),
                "rec_chains": ",".join(rchains), "rec_chain_seqs": rseqs,
            })
        print(f"  [SELECT] {pdb:4s} L={L:2d} | all_cl={len(clusters):3d} qual_HE={len(qual_he):3d} selected={len(chosen)}/{top_k} novel={sum(r['design_novel_vs_direct'] for r in reps if r['pdb']==pdb)}", flush=True)

    write_json(meta_dir / "selected_representatives.json", reps)
    np.savez_compressed(meta_dir / "selected_backbones.npz", **coords_map)
    print(f"[SELECT] Total selected={len(reps)} / {14*top_k} in {time.perf_counter()-t0:.1f}s", flush=True)
    return {"n_selected": len(reps)}


def _parse_mpnn_fasta(fa_path: Path, count: int, L: int, rec_chain_seqs: dict[str, str] | None = None) -> list[dict]:
    records = []
    for line in fa_path.read_text().splitlines():
        if line.startswith(">"):
            records.append([line[1:], ""])
        elif line.strip() and records:
            records[-1][1] += line.strip()
    out = []
    exp_rec = Counter(rec_chain_seqs.values()) if rec_chain_seqs else None
    for hdr, seq in records:
        vals = dict(re.findall(r"(\w+)\s*=\s*([^,\s]+)", hdr))
        if "id" not in vals and "sample" not in vals:
            continue
        parts = [p.strip() for p in re.split("[:/]", seq) if p.strip()]
        if exp_rec is not None:
            rem = Counter(exp_rec)
            non = []
            for p in parts:
                if rem[p] > 0:
                    rem[p] -= 1
                else:
                    non.append(p)
            if sum(rem.values()) != 0 or len(non) != 1:
                continue
            pep = non[0]
        else:
            pep = parts[-1]
        if len(pep) != L or not set(pep).issubset(VALID_AA20) or "C" in pep:
            continue
        idx = len(out) + 1
        out.append({"variant_id": f"s{idx:02d}", "sample_idx": idx, "sequence": pep})
        if len(out) >= count:
            break
    if len(out) != count:
        raise RuntimeError(f"Expected {count} Cys-free MPNN seqs in {fa_path}, got {len(out)}")
    return out


def run_design(out_dir: Path, num_seqs: int = 10, seed: int = 42, temp: float = 0.1) -> dict:
    t0 = time.perf_counter()
    meta_dir = out_dir / "_work_meta"
    reps = read_json(meta_dir / "selected_representatives.json")
    des_dir = out_dir / "design"
    des_dir.mkdir(parents=True, exist_ok=True)

    def _run_cmd(gpu: int, cmd: list[str], label: str):
        env = {**os.environ, "CUDA_VISIBLE_DEVICES": str(gpu), "PYTORCH_CUDA_ALLOC_CONF": "expandable_segments:True"}
        p = subprocess.run(cmd, env=env, capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(f"{label} gpu={gpu} failed:\n{p.stderr[-1500:]}\n{p.stdout[-800:]}")

    # 1. LigandMPNN (sidechain=1) across 8 GPUs
    lmpnn_out = des_dir / "ligandmpnn"
    lmpnn_out.mkdir(parents=True, exist_ok=True)
    l_todo = [r for r in reps if not (lmpnn_out / "seqs" / f"{r['rep_id']}.fa").is_file()]
    if l_todo:
        def _lmpnn_gpu(args):
            gpu, grp = args
            if not grp:
                return
            jp = lmpnn_out / f"paths_gpu{gpu}.json"
            write_json(jp, {r["pdb_path"]: "" for r in grp})
            _run_cmd(gpu, [
                LMPNN_PYTHON, LMPNN_SCRIPT, "--model_type", "ligand_mpnn",
                "--checkpoint_ligand_mpnn", LMPNN_CKPT,
                "--ligand_mpnn_use_atom_context", "1", "--ligand_mpnn_use_side_chain_context", "1",
                "--pdb_path_multi", str(jp), "--out_folder", str(lmpnn_out),
                "--chains_to_design", "B", "--omit_AA", "C",
                "--batch_size", str(num_seqs), "--number_of_batches", "1",
                "--temperature", str(temp), "--seed", str(seed),
                "--fasta_seq_separation", ":", "--save_pdb", "0", "--verbose", "0",
            ], "LigandMPNN")
        with ThreadPoolExecutor(max_workers=8) as ex:
            list(ex.map(_lmpnn_gpu, enumerate([l_todo[g::8] for g in range(8)])))
    print(f"[DESIGN] LigandMPNN done ({time.perf_counter()-t0:.1f}s)", flush=True)

    # 2. RFD4-IF (tsr_k=2.0, medium/flat, 14 reps -> first 10 Cys-free) across 8 GPUs
    rfd4_out = des_dir / "rfd4_if"
    rfd4_out.mkdir(parents=True, exist_ok=True)
    rfd4_json = rfd4_out / "rfd4_if_sequences.json"
    rfd4_seqs = read_json(rfd4_json) if rfd4_json.is_file() else {}
    r_todo = [r for r in reps if r["rep_id"] not in rfd4_seqs]
    if r_todo:
        r_sorted = sorted(r_todo, key=lambda r: -(sum(len(s) for s in r["rec_chain_seqs"].values()) + int(r["length"])))
        shards = [[] for _ in range(8)]
        for i, r in enumerate(r_sorted):
            g = i % 8 if (i // 8) % 2 == 0 else (7 - (i % 8))
            shards[g].append(r)

        def _rfd4_gpu(args):
            gpu, grp = args
            if not grp:
                return {}
            spec = {}
            for r in grp:
                rchains = [c.strip() for c in r["rec_chains"].split(",") if c.strip()]
                spec[r["rep_id"]] = {
                    "input": r["cif_path"],
                    "conditions": {
                        "C_SEQ": {"true": [{"select": f"sel('{c}')"} for c in rchains]},
                        "C_CRD": {"true": [{"select": f"sel('{c}/*/*/[N,CA,C,O]')"} for c in rchains] + [{"select": "sel('B/*/*/[N,CA,C,O]')"}]},
                        "C_SEQ_PROB_CYS": {"0.0": [{"select": "sel('B')"}]},
                    },
                }
            sp = rfd4_out / f"spec_gpu{gpu}.yaml"
            sp.write_text(yaml.safe_dump(spec, sort_keys=False, default_flow_style=False))
            gout = rfd4_out / f"gpu{gpu}"
            inf_dir = gout / "inference_samples"
            have_all = inf_dir.is_dir() and all(
                len(list(inf_dir.rglob(f"{r['rep_id']}_*_generated.cif*"))) >= num_seqs + 4 for r in grp
            )
            if not have_all:
                max_tot = max(sum(len(s) for s in r["rec_chain_seqs"].values()) + int(r["length"]) for r in grp)
                rfd4_bs = 2 if max_tot >= 420 else (7 if max_tot >= 330 else 14)
                _run_cmd(gpu, [
                    RFD4_RUN_SH, "generate", f"inputs={sp}", f"out_dir={gout}",
                    "generation=inverse_folding", "recycle_strategy=medium/flat",
                    "generation.model.local_latents.simulation_step_params.tsr_k=2.0",
                    f"num_replicates={num_seqs + 4}", f"batch_size={rfd4_bs}",
                    f"seed={seed}", f"hf_ckpt_path={RFD4_CKPT}",
                    "compile_lengths=null", "compress_outputs=true", "skip_existing=true",
                    "prevalidate_inputs=true", "num_workers=1", "~metrics", f"hydra.run.dir={gout / 'hydra'}",
                ], f"RFD4-IF-gpu{gpu}")
            import zstandard
            dctx = zstandard.ZstdDecompressor()
            parsed = {}
            for r in grp:
                rid, L = r["rep_id"], int(r["length"])
                exp_rec = Counter(r["rec_chain_seqs"].values())
                files = sorted(
                    inf_dir.rglob(f"{rid}_*_generated.cif*"),
                    key=lambda p: int(re.search(r"(\d+)_generated\.cif", p.name)[1]),
                )
                slist = []
                for fp in files:
                    if fp.suffix == ".zst":
                        with fp.open("rb") as fh, dctx.stream_reader(fh) as reader:
                            txt = reader.read().decode("utf-8")
                    else:
                        txt = fp.read_text(encoding="utf-8")
                    mol = gemmi.make_structure_from_block(gemmi.cif.read_string(txt).sole_block())
                    cseqs = []
                    for ch in mol[0]:
                        seq_c = "".join(AA1.get(res.name.strip().upper(), "X") for res in ch if res.entity_type == gemmi.EntityType.Polymer or res.name.strip().upper() in AA1)
                        if seq_c:
                            cseqs.append((ch.name, seq_c))
                    rem = Counter(exp_rec)
                    non = []
                    for cn, cs in cseqs:
                        if rem[cs] > 0:
                            rem[cs] -= 1
                        else:
                            non.append((cn, cs))
                    if sum(rem.values()) != 0 or len(non) != 1 or len(non[0][1]) != L:
                        raise RuntimeError(f"RFD4-IF chain mismatch in {fp}")
                    pep = non[0][1]
                    if not set(pep).issubset(VALID_AA20) or "C" in pep:
                        continue
                    idx_s = len(slist) + 1
                    slist.append({"variant_id": f"s{idx_s:02d}", "sample_idx": idx_s, "sequence": pep})
                    if len(slist) >= num_seqs:
                        break
                if len(slist) < num_seqs:
                    raise RuntimeError(f"RFD4-IF yielded {len(slist)}/{num_seqs} for {rid}")
                parsed[rid] = slist
            shutil.rmtree(gout / "hydra", ignore_errors=True)
            return parsed

        with ThreadPoolExecutor(max_workers=8) as ex:
            for part in ex.map(_rfd4_gpu, enumerate(shards)):
                rfd4_seqs.update(part)
        write_json(rfd4_json, rfd4_seqs)
    print(f"[DESIGN] RFD4-IF done ({time.perf_counter()-t0:.1f}s)", flush=True)

    design_rows = []
    for r in reps:
        rid, pdb, L = r["rep_id"], r["pdb"], int(r["length"])
        for item in _parse_mpnn_fasta(lmpnn_out / "seqs" / f"{rid}.fa", num_seqs, L, r.get("rec_chain_seqs")):
            design_rows.append({"rep_id": rid, "pdb": pdb, "length": L, "designer": "ligandmpnn", **item})
        for item in rfd4_seqs[rid]:
            design_rows.append({"rep_id": rid, "pdb": pdb, "length": L, "designer": "rfd4_if", **item})
    write_json(meta_dir / "designed_sequences.json", design_rows)
    # Only need AF3 for Hybrid 5+5 by default? Wait: running ALL 20 (or Hybrid 5+5) — let's check count!
    hyb_keys = sorted({(x["pdb"], x["sequence"]) for x in design_rows if x["sample_idx"] <= 5})
    all_keys = sorted({(x["pdb"], x["sequence"]) for x in design_rows})
    print(f"[DESIGN] Hybrid 5+5 unique AF3 keys={len(hyb_keys)} | Full LM+RF unique={len(all_keys)}", flush=True)
    return {"hyb_keys": len(hyb_keys), "all_keys": len(all_keys)}


def run_af3(out_dir: Path, hybrid_only: bool = True) -> dict:
    t0 = time.perf_counter()
    meta_dir = out_dir / "_work_meta"
    design_rows = read_json(meta_dir / "designed_sequences.json")
    if hybrid_only:
        unique_keys = sorted({(x["pdb"], x["sequence"]) for x in design_rows if x["sample_idx"] <= 5})
    else:
        unique_keys = sorted({(x["pdb"], x["sequence"]) for x in design_rows})
    pdbs = sorted({p for p, _ in unique_keys})
    templates = {pdb: load_canonical_template_14(pdb) for pdb in pdbs}

    own_root = out_dir / "af3_predictions"
    own_root.mkdir(parents=True, exist_ok=True)
    pred_paths = {}
    pending = []
    for pdb, seq in unique_keys:
        tag = "lin_" + seq.lower()
        # Check read-only shared cache first, then own_root
        found = None
        for root in (SHARED_AF3, own_root):
            cand = root / pdb / tag
            if (cand / ".complete").is_file():
                try:
                    ev = [cand / "input.json"] if (cand / "input.json").is_file() else []
                    v3_af3._verify(cand, ev, templates[pdb], seq, AF3_GRID)
                    found = (str(cand), "shared_reused" if root == SHARED_AF3 else "local_reused")
                    break
                except Exception:
                    pass
        if found:
            pred_paths[f"{pdb}:{seq}"] = {"path": found[0], "status": found[1]}
        else:
            pending.append((pdb, seq))

    print(f"[AF3] Unique keys={len(unique_keys)} | reused={len(pred_paths)} | pending_gpu={len(pending)}", flush=True)
    if pending:
        raw_m = read_json(MACHINE_JSON)
        work_dir = out_dir / "_work_af3"
        work_dir.mkdir(parents=True, exist_ok=True)
        machine = {
            "af3_python": raw_m["af3_python"],
            "af3_root": raw_m["af3_root"],
            "model_dir": raw_m["model_dir"],
            "jax_cache_dir": str(work_dir / "jax_cache"),
        }
        worker_templates = {pdb: v3_af3._worker_template(templates[pdb], work_dir / "templates" / pdb) for pdb in pdbs}
        by_pdb = defaultdict(list)
        for pdb, seq in pending:
            by_pdb[pdb].append(seq)
            (own_root / pdb).mkdir(parents=True, exist_ok=True)

        shard_size = min(16, max(4, math.ceil(len(pending) / 24)))
        raw_shards = []
        for pdb, seqs in sorted(by_pdb.items()):
            rec_L = len(templates[pdb]["sequences"][0]["protein"]["sequence"])
            bucket = max(128, 64 * math.ceil((rec_L + len(seqs[0])) / 64))
            for idx_s in range(0, len(seqs), shard_size):
                chunk = seqs[idx_s : idx_s + shard_size]
                raw_shards.append((len(chunk) * (bucket ** 2), pdb, f"{pdb}_sh{idx_s // shard_size:03d}", chunk))
        raw_shards.sort(key=lambda x: -x[0])
        jobs = [(pdb, sh_id, chunk, worker_templates[pdb], own_root / pdb) for _, pdb, sh_id, chunk in raw_shards]
        print(f"[AF3] Running {len(pending)} predictions in {len(jobs)} shards on 8x RTX 4090...", flush=True)
        v3_af3._run_persistent_shards(
            jobs, gpus=[0, 1, 2, 3, 4, 5, 6, 7], work=work_dir, cpu_threads=1,
            machine=machine, min_bucket=128, grid=AF3_GRID, save_input=True, source_run=str(out_dir),
        )
        for pdb, seq in pending:
            cand = own_root / pdb / ("lin_" + seq.lower())
            ev = [cand / "input.json"] if (cand / "input.json").is_file() else []
            v3_af3._verify(cand, ev, templates[pdb], seq, AF3_GRID)
            pred_paths[f"{pdb}:{seq}"] = {"path": str(cand), "status": "computed"}
        shutil.rmtree(work_dir / "jax_cache", ignore_errors=True)

    write_json(meta_dir / "af3_prediction_paths.json", pred_paths)
    print(f"[AF3] Verified all {len(pred_paths)} predictions in {time.perf_counter()-t0:.1f}s", flush=True)
    return {"total": len(pred_paths), "computed": len(pending)}


def _parse_primary_af3(pred_dir: Path, seq: str, rec_seq: str, rec_ref_bb: np.ndarray,
                       q_idx: list[int], t_idx: list[int]) -> dict:
    """Select primary model across 15 samples by AF3 ranking_score and Kabsch-align receptor 4-atom backbone."""
    best = None
    for seed, sample in AF3_GRID:
        sdir = pred_dir / f"seed-{seed}_sample-{sample}"
        if not sdir.is_dir():
            continue
        cif, cjson = v3_af3._sample_files(sdir)
        sc = json.loads(v3_af3.read_text(cjson))
        rscore = float(sc.get("ranking_score", -1.0))
        key = (rscore, -seed, -sample)
        if best is None or key > best[0]:
            best = (key, seed, sample, cif, sc)
    if best is None:
        raise FileNotFoundError(f"No AF3 samples found in {pred_dir}")
    _, seed, sample, cif, sc = best
    pred_rec_bb, pred_pep_bb, pep_plddt = v3_af3.read_model_sample(cif, seq, receptor_sequence=rec_seq)
    conf = v3_af3.confidence(sc)
    moving = pred_rec_bb[q_idx].reshape(-1, 3)
    fixed = rec_ref_bb[t_idx].reshape(-1, 3)
    rot, trans, rec_rmsd = kabsch_align(moving, fixed)
    aligned_pep = pred_pep_bb @ rot + trans
    return {
        "primary_model": f"seed-{seed}_sample-{sample}",
        "plddt": float(pep_plddt),
        "iptm": float(conf["iptm"]),
        "aligned_pep_bb": aligned_pep,
        "rec_align_rmsd_A": float(rec_rmsd),
    }


def run_evaluate(bench_dir: Path, out_dir: Path, hybrid_only: bool = True, panel: str = "dev14") -> dict:
    t0 = time.perf_counter()
    meta_dir = out_dir / "_work_meta"
    reps = read_json(meta_dir / "selected_representatives.json")
    design_rows = read_json(meta_dir / "designed_sequences.json")
    pred_paths = read_json(meta_dir / "af3_prediction_paths.json")
    with np.load(meta_dir / "selected_backbones.npz", allow_pickle=False) as cz:
        coords_map = {k: np.asarray(cz[k], dtype=np.float64) for k in cz.files}

    cfg = load_config()
    physics = cfg["physics"]
    frac = float(physics["vdw_fraction"])

    pdbs = sorted({r["pdb"] for r in reps})
    templates = {pdb: load_canonical_template_14(pdb) for pdb in pdbs}
    rec_meta = {}
    direct_valid = {}
    for pdb in pdbs:
        prep_doc = read_json(bench_dir / "prepared" / f"{pdb}_h5/prepare/receptor.json")
        receptor = prep_doc["receptor"]
        rec_xyz, rec_rad, _ = receptor_arrays(receptor)
        rec_bb = np.array([[receptor["atoms"][r["atoms"][n]]["xyz"] for n in BACKBONE] for r in receptor["residues"]], float)
        prot = templates[pdb]["sequences"][0]["protein"]
        t0_item = prot["templates"][0]
        rec_meta[pdb] = (prot["sequence"], rec_bb, list(t0_item["queryIndices"]), list(t0_item["templateIndices"]),
                         rec_xyz, rec_rad, cKDTree(rec_xyz), float(rec_rad.max(initial=0.0)))
        direct_valid[pdb] = load_direct_valid(pdb, panel=panel)

    # Parse unique predictions once
    parsed_preds = {}
    for key, info in pred_paths.items():
        pdb, seq = key.split(":", 1)
        rseq, rbb, qi, ti, *_ = rec_meta[pdb]
        parsed_preds[(pdb, seq)] = _parse_primary_af3(Path(info["path"]), seq, rseq, rbb, qi, ti)

    pred_csv_rows = []
    by_rd = defaultdict(list)
    for dr in design_rows:
        if hybrid_only and dr["sample_idx"] > 5:
            continue
        rid, pdb, L, seq = dr["rep_id"], dr["pdb"], int(dr["length"]), dr["sequence"]
        des_bb = coords_map[rid]
        pr = parsed_preds[(pdb, seq)]
        pred_bb = pr["aligned_pep_bb"]
        bb_rmsd = float(np.sqrt(np.mean(np.sum((des_bb - pred_bb) ** 2, axis=-1))))
        dtor = max_dtorsion_deg(des_bb, pred_bb)
        is_hit = bool(pr["plddt"] > 70.0 and pr["iptm"] > 0.70 and bb_rmsd < 2.5)
        is_hit60 = bool(is_hit and dtor < 60.0)
        is_high = bool(is_hit and pr["plddt"] > 85.0 and pr["iptm"] > 0.85)
        # pred_vs_ref_full_070
        _, _, _, _, rec_xyz, rec_rad, rec_tree, rec_rmax = rec_meta[pdb]
        bb_radii = np.tile([physics["element_radii"][e] for e in ("N", "C", "C", "O")], L)
        flat = pred_bb.reshape(-1, 3)
        intra_c = vdw_clash_count(flat, bb_radii, vdw_fraction=frac, pairs=backbone_nonbonded_pairs(L, cyclic=False))
        rec_c = 0
        if not intra_c and len(rec_rad):
            hits = rec_tree.query_ball_point(flat, np.nextafter(frac * (bb_radii + rec_rmax), np.inf))
            f = np.repeat(np.arange(len(flat)), [len(h) for h in hits])
            s = np.asarray([j for h in hits for j in h], dtype=int)
            if len(f):
                rec_c = vdw_clash_count(flat, bb_radii, vdw_fraction=frac, pairs=(f, s), other_xyz=rec_xyz, other_radii=rec_rad)
        pred_f070 = (intra_c == 0 and rec_c == 0)

        row = {
            "rep_id": rid, "pdb": pdb, "length": L, "length_bucket": length_bucket(L),
            "designer": dr["designer"], "variant_id": dr["variant_id"], "sample_idx": dr["sample_idx"],
            "sequence": seq, "af3_status": pred_paths[f"{pdb}:{seq}"]["status"],
            "primary_model": pr["primary_model"], "plddt": round(pr["plddt"], 2),
            "iptm": round(pr["iptm"], 4), "bb_rmsd_A": round(bb_rmsd, 4),
            "max_dtorsion_deg": round(dtor, 2), "pred_vs_ref_full_070": pred_f070,
            "hit": is_hit, "hit_60": is_hit60, "high_hit": is_high,
            "rec_align_rmsd_A": round(pr["rec_align_rmsd_A"], 4),
        }
        pred_csv_rows.append(row)
        by_rd[(rid, dr["designer"])].append({**row, "_pred_bb": pred_bb})

    rep_csv_rows = []
    # Deduplicated 1-rep refolded final-state clusters per pdb
    by_pdb_hit_bbs = defaultdict(list)
    by_pdb_h60_bbs = defaultdict(list)
    by_pdb_dn60_bbs = defaultdict(list)

    for r in reps:
        rid, pdb = r["rep_id"], r["pdb"]
        lm = sorted(by_rd[(rid, "ligandmpnn")], key=lambda x: x["sample_idx"])[:5]
        rf = sorted(by_rd[(rid, "rfd4_if")], key=lambda x: x["sample_idx"])[:5]
        hyb = lm + rf
        hits = [x for x in hyb if x["hit"]]
        h60s = [x for x in hyb if x["hit_60"]]
        best_hit = max(hits, key=lambda x: (x["iptm"], -x["bb_rmsd_A"])) if hits else None
        best_h60 = max(h60s, key=lambda x: (x["iptm"], -x["bb_rmsd_A"])) if h60s else None
        refold_nov = False
        best_refold_nn = 0.0
        if h60s:
            d_bbs = direct_valid[pdb]
            if len(d_bbs) > 0:
                nns = [(min_bb_rmsd(x["_pred_bb"], d_bbs), x) for x in h60s]
                dn_cands = [(nn, x) for nn, x in nns if nn >= 2.5 and r["design_novel_vs_direct"]]
                if dn_cands:
                    refold_nov = True
                    best_refold_nn, best_dn = max(dn_cands, key=lambda pair: (pair[1]["iptm"], -pair[1]["bb_rmsd_A"]))
                    by_pdb_dn60_bbs[pdb].append(best_dn["_pred_bb"])
                else:
                    best_refold_nn = max(nn for nn, _ in nns)
            else:
                best_refold_nn = -1.0
        if best_hit:
            by_pdb_hit_bbs[pdb].append(best_hit["_pred_bb"])
        if best_h60:
            by_pdb_h60_bbs[pdb].append(best_h60["_pred_bb"])

        rep_csv_rows.append({
            "rep_id": rid, "pdb": pdb, "length": r["length"], "length_bucket": r["length_bucket"],
            "rank": r["rank"], "cluster_size": r["cluster_size"], "n_distinct_seeds": r["n_distinct_seeds"],
            "n_distinct_sources": r["n_distinct_sources"], "ss_class": r["ss_class"],
            "n_overlap": r["n_overlap"], "n_direct": r["n_direct"],
            "src_disp_A": r["src_disp_A"], "design_nn_to_direct_A": r["design_nn_to_direct_A"],
            "design_novel_vs_direct": r["design_novel_vs_direct"],
            "hyb55_hit": bool(hits), "hyb55_hit_60": bool(h60s),
            "hyb55_dual_novel_hit60": bool(refold_nov),
            "best_hit60_iptm": best_h60["iptm"] if best_h60 else "",
            "best_hit60_rmsd_A": best_h60["bb_rmsd_A"] if best_h60 else "",
            "best_hit60_dtor_deg": best_h60["max_dtorsion_deg"] if best_h60 else "",
            "best_refold_nn_to_direct_A": round(best_refold_nn, 4) if (h60s and best_refold_nn >= 0) else "",
        })

    # Compute 1-rep deduplicated final-state counts
    dedup_hit = sum(cluster_poses(bbs, 2.5).n_clusters for bbs in by_pdb_hit_bbs.values() if bbs)
    dedup_h60 = sum(cluster_poses(bbs, 2.5).n_clusters for bbs in by_pdb_h60_bbs.values() if bbs)
    dedup_dn60 = sum(cluster_poses(bbs, 2.5).n_clusters for bbs in by_pdb_dn60_bbs.values() if bbs)

    # Tier summary
    panel_targets = load_panel_targets(panel)
    if panel == "dev14":
        tiers = [
            ("ALL14(42)", lambda L: True, 42),
            ("L6-9(12)", lambda L: 6 <= L <= 9, 12),
            ("L10-11(6)", lambda L: 10 <= L <= 11, 6),
            ("L12-14(9)", lambda L: 12 <= L <= 14, 9),
            ("L6-14(27)", lambda L: 6 <= L <= 14, 27),
            ("L15-18(12)", lambda L: 15 <= L <= 18, 12),
            ("L19(3)", lambda L: L == 19, 3),
        ]
    else:
        tiers = [
            ("NEW14_ALL(42)", lambda L: True, 42),
            ("L6-11(18)", lambda L: 6 <= L <= 11, 18),
            ("L12-14(9)", lambda L: 12 <= L <= 14, 9),
            ("L6-14(27)", lambda L: 6 <= L <= 14, 27),
            ("L15-20(15)", lambda L: 15 <= L <= 20, 15),
        ]
    tier_rows = []
    for tname, pred, denom in tiers:
        sub = [r for r in rep_csv_rows if pred(int(r["length"]))]
        n_hit = sum(r["hyb55_hit"] for r in sub)
        n_h60 = sum(r["hyb55_hit_60"] for r in sub)
        n_dn60 = sum(r["hyb55_dual_novel_hit60"] for r in sub)
        tier_rows.append({
            "tier": tname, "slots_denom": denom, "selected_slots": len(sub),
            "hyb55_hit": n_hit, "hyb55_hit_rate": round(n_hit / denom, 4),
            "hyb55_hit60": n_h60, "hyb55_hit60_rate": round(n_h60 / denom, 4),
            "hyb55_dual_novel_hit60": n_dn60,
        })

    def write_csv(path: Path, rows: list[dict]):
        if not rows:
            return
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(out_dir / "v5_representatives.csv", rep_csv_rows)
    write_csv(out_dir / "v5_af3_predictions.csv", pred_csv_rows)
    write_csv(out_dir / "v5_tier_summary.csv", tier_rows)

    hit_preds = [x for x in pred_csv_rows if x["hit"]]
    pred_f070_rate = sum(x["pred_vs_ref_full_070"] for x in hit_preds) / max(1, len(hit_preds))
    summary = {
        "engine_version": git_version(ENGINE_DIR),
        "benchmark_dir": str(bench_dir),
        "n_selected_slots": len(rep_csv_rows),
        "n_unique_af3": len(parsed_preds),
        "dedup_1rep_final_clusters": {"hit": dedup_hit, "hit_60": dedup_h60, "dual_novel_hit60": dedup_dn60},
        "pred_vs_ref_full_070_among_hits": {"pass": sum(x["pred_vs_ref_full_070"] for x in hit_preds), "total": len(hit_preds), "rate": round(pred_f070_rate, 4)},
        "tiers": tier_rows,
        "reference_stage4b_hybrid55": {
            "1211_stitch_ALL14": "26/42 (61.9%) Hit | 21/42 (50.0%) Hit_60 | 8 dual-novel Hit_60 (3plu used H8; 0/12 Hit_60 on L15-18)",
            "direct_100h_ALL14": "36/42 (85.7%) Hit | 34/42 (81.0%) Hit_60",
        },
    }
    write_json(out_dir / "summary.json", summary)

    lines = [
        "# `v5` 精简引擎下游可设计性实证报告（`Hybrid 5+5` + 15-模型 AF3，严 `H5` 全 14 靶）",
        "",
        f"- **引擎版本**：`{summary['engine_version']['commit']}`（`dirty={summary['engine_version']['dirty']}`）；唯一 AF3 预测：`{len(parsed_preds)}` 条；命中预测 `pred_vs_ref_full_070` 通过率：`{summary['pred_vs_ref_full_070_among_hits']['pass']}/{summary['pred_vs_ref_full_070_among_hits']['total']} ({100*pred_f070_rate:.1f}%)`",
        f"- **终态 `1-rep` 去重簇（`<2.5 Å`）**：`Hit = {dedup_hit}`、`Hit_60 = {dedup_h60}`、`dual_novel_Hit60 = {dedup_dn60}`",
        "",
        "## 分层可设计性总表（`Hybrid 5+5` 主口径，对比历史 Stage 4B）",
        "",
        "| 长度分层 | `v5` 入选 / 分母 | **`v5` `Hit` (`p@10`)** | **`v5` `Hit_60` (`p@10_60`)** | **`v5` 双态新颖 `Hit_60`** | 历史 `1211` `Hit / Hit_60 (DN60)` | `Direct 100H` `Hit / Hit_60` |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    ref_map = {
        "ALL14(42)": ("26/42 (61.9%) / 21/42 (50.0%) (8)", "36/42 (85.7%) / 34/42 (81.0%)"),
        "L6-9(12)": ("10/12 (83.3%) / 9/12 (75.0%) (1)", "9/12 (75.0%) / 8/12 (66.7%)"),
        "L10-11(6)": ("6/6 (100.0%) / 6/6 (100.0%) (2)", "6/6 (100.0%) / 6/6 (100.0%)"),
        "L12-14(9)": ("6/9 (66.7%) / 4/9 (44.4%) (4)", "8/9 (88.9%) / 8/9 (88.9%)"),
        "L6-14(27)": ("22/27 (81.5%) / 19/27 (70.4%) (7)", "23/27 (85.2%) / 22/27 (81.5%)"),
        "L15-18(12)": ("1/12 (8.3%) / 0/12 (0.0%) (0)", "10/12 (83.3%) / 9/12 (75.0%)"),
        "L19(3)": ("3/3 (100.0%) / 2/3 (66.7%) (1)", "3/3 (100.0%) / 3/3 (100.0%)"),
    }
    for tr in tier_rows:
        r1211, rdir = ref_map.get(tr["tier"], ("—", "—"))
        lines.append(
            f"| `{tr['tier']}` | {tr['selected_slots']} / {tr['slots_denom']} "
            f"| **{tr['hyb55_hit']}/{tr['slots_denom']} ({100*tr['hyb55_hit_rate']:.1f}%)** "
            f"| **{tr['hyb55_hit60']}/{tr['slots_denom']} ({100*tr['hyb55_hit60_rate']:.1f}%)** "
            f"| **{tr['hyb55_dual_novel_hit60']}** | {r1211} | {rdir} |"
        )
    lines.extend([
        "",
        "## 逐靶点明细（`v5` Top-3 `Hybrid 5+5`）",
        "",
        "| 靶点 | `L` | 入选槽 | `Hit` | `Hit_60` | 双态新颖 `Hit_60` | 入选簇大小 | `SS` 分类 |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ])
    for pdb, L in panel_targets:
        sub = [r for r in rep_csv_rows if r["pdb"] == pdb]
        lines.append(
            f"| `{pdb}` | {L} | {len(sub)}/3 | {sum(r['hyb55_hit'] for r in sub)}/{len(sub)} "
            f"| {sum(r['hyb55_hit_60'] for r in sub)}/{len(sub)} | {sum(r['hyb55_dual_novel_hit60'] for r in sub)} "
            f"| {','.join(str(r['cluster_size']) for r in sub) or '-'} | {','.join(r['ss_class'] for r in sub) or '-'} |"
        )
    (out_dir / "REPORT.md").write_text("\n".join(lines) + "\n")
    print(f"[EVAL] Done in {time.perf_counter()-t0:.1f}s | Report: {out_dir / 'REPORT.md'}", flush=True)
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--benchmark-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seeds", nargs="+", type=int, default=[42, 101, 102])
    ap.add_argument("--top-k", type=int, default=3)
    ap.add_argument("--panel", default="dev14", choices=["dev14", "new14"])
    ap.add_argument("--arm", default="v5", choices=["v5", "1211"])
    ap.add_argument("--phase", default="all", choices=["select", "design", "af3", "evaluate", "all"])
    args = ap.parse_args()

    bench_dir = Path(args.benchmark_dir).resolve()
    out_dir = Path(args.out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.phase in ("select", "all"):
        run_select(bench_dir, out_dir, args.seeds, args.top_k, panel=args.panel, arm=args.arm)
    if args.phase in ("design", "all"):
        run_design(out_dir)
    if args.phase in ("af3", "all"):
        run_af3(out_dir, hybrid_only=True)
    if args.phase in ("evaluate", "all"):
        run_evaluate(bench_dir, out_dir, hybrid_only=True, panel=args.panel)


if __name__ == "__main__":
    main()
