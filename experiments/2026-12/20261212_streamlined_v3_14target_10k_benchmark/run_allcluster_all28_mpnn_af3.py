# Experiment: 20261212_streamlined_v3_14target_10k_benchmark | Date: 2026-12-13 | Engine: c25ccb4
# Purpose: Phase 0 full-cluster external consistency benchmark across all 28 targets (ProteinMPNN p@10 + Raw p@1 + 15-model AF3).
#!/usr/bin/env python3
"""All-Cluster-Center External Designability Evaluation for ALL 28 Targets (L6-20, seed=42, v5 vs 1211).

Unified downstream standard:
  - Primary redesign: `ProteinMPNN` (`proteinmpnn_v_48_020.pt`, T=0.1, omit_AA=C, 10 seqs, seed=42)
  - Reference native: `1` stitched inherited `Raw` sequence per cluster representative
  - Structure prediction: `15`-model AF3 (`seeds [42,43,44] x 5 samples`), deduplicated by `(pdb, seq)`
    across all clusters, arms, and routes (`mpnn` + `raw`), reusing verified predictions from all local
    AF3 archives (including `runs/shared/af3`).

Eliminates inter-cluster ranking & Top-K truncation confounders by evaluating EVERY core cluster
representative produced under fixed 10K search budget (`seed=42`) for both `v5` (`c25ccb4`) and
`1211 Stage 2C` under one identical zero-scoring clustering & evaluation protocol:

  1. Qualification: `covalent_core_ok` + `full_070` + `H5` interface feasible (identical to P0).
  2. Clustering & Representative: `cluster_poses(core_coords, radius_A=2.5, order=None)`, evaluating
     every returned `representative_indices` (lexicographical first member; pairwise dist >= 2.5 A).
     Asserts exact cluster-count parity with `p0_upstream_unified_28targets.csv` at prepare, run, and
     evaluate entrypoints.
  3. Sequence Design: Single unified `ProteinMPNN` (`10` Cys-free sequences, `T=0.1`, `seed=42`),
     strictly keyed by `(pdb, bb_hash)` so identical geometries are designed once and never mis-bound.
     Each GPU shard writes to its own isolated directory (`design_proteinmpnn/{stage}/gpu{g}`);
     incomplete shards are quarantined and replayed cleanly for exact RNG determinism.
     Native `raw_sequence` is decoded directly from each arm's archived `sources.npz` + `pool.npz`
     with geometric sanity checks (`max_diff < 2.5 A` against evaluated `agu_xyz`).
  4. Structure Prediction: 15-model AF3 verified via `v3_af3._verify` on every cache hit, post-run,
     and standalone evaluate; any corrupt directory in `own_root` is quarantined before dispatch.
  5. Staged Execution & Blind Discipline (5 stages covering all 28 targets, 2,273 core clusters):
       - Stage 1 (`l16_20`):       7 targets, 143 clusters (`v5=109, 1211=34`)
       - Stage 2 (`l11_15_dev14`): 5 targets, 490 clusters (`v5=388, 1211=102`)
       - Stage 3 (`l11_15_new14`): 6 targets, 762 clusters (`v5=533, 1211=229`)
       - Stage 4 (`l6_10_dev14`):  5 targets, 406 clusters (`v5=218, 1211=188`)
       - Stage 5 (`l6_10_new14`):  5 targets, 472 clusters (`v5=280, 1211=192`)
     Single-stage runs write only to `stage_summaries/{stage}`; root deliverables (3 core CSVs +
     summary.json + REPORT.md) are written only when all 5 stages are complete.
     Headline metrics strictly use `ProteinMPNN (p@10)` (`mpnn_p10_hit60`); `Raw (p@1)` is reported
     separately in dedicated columns and summary tables without confounding.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from contextlib import contextmanager
import csv
import fcntl
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

_PHASE = ""
if "--phase" in sys.argv:
    _i = sys.argv.index("--phase")
    _PHASE = sys.argv[_i + 1] if _i + 1 < len(sys.argv) else ""
if _PHASE in ("prepare", "evaluate"):
    os.environ["CUDA_VISIBLE_DEVICES"] = ""

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import gemmi
import numpy as np
from scipy.spatial import cKDTree

EXP_DIR = Path(__file__).resolve().parent
REPO_ROOT = EXP_DIR.parents[2]
sys.path.insert(0, str(REPO_ROOT / "benchmark"))
sys.path.insert(0, str(EXP_DIR))
import run_v5_designability_af3 as base  # noqa: E402
import audit_replay as ar  # noqa: E402
import run_p0_unified_audit as p0  # noqa: E402

from fragment_stitch_v3.common import git_version, read_json, write_json, write_npz  # noqa: E402
from fragment_stitch_v3.config import load_config  # noqa: E402
from fragment_stitch_v3.evaluate import af3 as v3_af3  # noqa: E402
from fragment_stitch_v3.geometry import (  # noqa: E402
    backbone_nonbonded_pairs,
    cluster_poses,
    evaluate_interface,
    vdw_clash_count,
)
from fragment_stitch_v3.pool import SourceLibrary, load_pool  # noqa: E402
from fragment_stitch_v3.structures import AA1, AA3, BACKBONE, receptor_arrays, resolve_epitope  # noqa: E402

RUNS_EXP = base.RUNS_FS / "20261212_streamlined_v3_14target_10k_benchmark"
DEFAULT_OUT = RUNS_EXP / "20261213_allcluster_all28_mpnn_p10_raw"

DEV14_1211_STEP1 = (
    base.RUNS_FS
    / "20261211_decoupled_backbone_evaluation_and_calibration"
    / "20261211_stage2b_rigid_body_and_5seed_cpu"
    / "step1_v2_rigid_body_seed42"
)

DEV14_V5_RUN1 = RUNS_EXP / "20261213_v5_dev14_designability_af3"
DEV14_V5_DIR = RUNS_EXP / "20261213_v5_dev14_selector_2x2_af3"
NEW14_1211_DIR = RUNS_EXP / "20261213_1211_new14_designability_af3"
NEW14_V5_AB_DIR = RUNS_EXP / "20261213_v5_new14_selector_ab_af3"
FINAL_P10_DIR = RUNS_EXP / "20261213_all28_rfd4if_p10_final"
P0_UPSTREAM_CSV = RUNS_EXP / "20261213_p0_unified_replay_audit/p0_upstream_unified_28targets.csv"

LMPNN_PYTHON = "/home/junjiechen/miniforge3/envs/ligandmpnn/bin/python"
LMPNN_SCRIPT = "/home/junjiechen/install/LigandMPNN/run-no-pdb.py"
PMPNN_CKPT = "/home/junjiechen/install/LigandMPNN/model_params/proteinmpnn_v_48_020.pt"
MPNN_TEMP = 0.1
MPNN_SEED = 42
MPNN_NUM_SEQS = 10

STAGE_ORDER = ("l16_20", "l11_15_dev14", "l11_15_new14", "l6_10_dev14", "l6_10_new14")


def _length_bucket(L: int) -> str:
    if L <= 10:
        return "L6-10"
    if L <= 15:
        return "L11-15"
    return "L16-20"


def _manuscript_regime(L: int) -> str:
    return "L6-12_MAIN" if L <= 12 else "L13-20_SUPPL"


def _target_stage(panel: str, L: int) -> str:
    if L >= 16:
        return "l16_20"
    if L >= 11:
        return "l11_15_dev14" if panel == "dev14" else "l11_15_new14"
    return "l6_10_dev14" if panel == "dev14" else "l6_10_new14"


def _stage_targets(stage: str) -> list[tuple[str, str, int]]:
    dev14 = [("dev14", p, L) for p, L in base.load_panel_targets("dev14")]
    new14 = [("new14", p, L) for p, L in base.load_panel_targets("new14")]
    all28 = dev14 + new14
    if stage == "all":
        out = []
        for s in STAGE_ORDER:
            out.extend(_stage_targets(s))
        return out
    if stage not in STAGE_ORDER:
        raise ValueError(f"Unknown stage: {stage}")
    return [(pa, p, L) for pa, p, L in all28 if _target_stage(pa, L) == stage]


def _bb_key(r: dict) -> str:
    return f"{r['pdb']}:{r['bb_hash']}"


@contextmanager
def _exclusive_out_lock(out_dir: Path):
    """Prevent concurrent writers on the same out_dir from clobbering shared metadata."""
    out_dir.mkdir(parents=True, exist_ok=True)
    lock_path = out_dir / ".run.lock"
    fh = lock_path.open("a+")
    try:
        try:
            fcntl.flock(fh.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(f"Another process holds lock on {out_dir} ({lock_path})") from exc
        yield
    finally:
        try:
            fcntl.flock(fh.fileno(), fcntl.LOCK_UN)
        finally:
            fh.close()


def _validate_raw_sequence(seq: object, expected_len: int, context: str) -> str:
    s = str(seq or "")
    if len(s) != expected_len or not set(s).issubset(base.VALID_AA20):
        raise ValueError(f"Invalid raw_sequence for {context} (expected L={expected_len}, AA20): {s!r}")
    return s


def _valid_mpnn_slist(slist: list[dict], expected_len: int, num_seqs: int = MPNN_NUM_SEQS) -> list[dict] | None:
    """Validate exact sample_idx == 1..num_seqs, peptide length, valid AA20, and Cys-free."""
    if not isinstance(slist, list):
        return None
    by_idx = {}
    for item in slist:
        if not isinstance(item, dict):
            return None
        idx = int(item.get("sample_idx", -1))
        seq = str(item.get("sequence", ""))
        if 1 <= idx <= num_seqs:
            if idx in by_idx:
                return None
            if len(seq) != expected_len or not set(seq).issubset(base.VALID_AA20) or "C" in seq:
                return None
            by_idx[idx] = {"variant_id": f"s{idx:02d}", "sample_idx": idx, "sequence": seq}
    if len(by_idx) != num_seqs:
        return None
    return [by_idx[i] for i in range(1, num_seqs + 1)]


def _export_mpnn_pdb_only(receptor: dict, bb: np.ndarray, pep_seq: str, pdb_path: Path) -> tuple[list[str], dict[str, str]]:
    """Export crystal heavy-atom receptor (split into A, C, D... on C-N > 2.2 A) + peptide chain B PDB."""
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
            add_res(ch, num, r["name"], alist)
        rec_chain_seqs[cname] = "".join(s_chars)
        model.add_chain(ch)

    pep_ch = gemmi.Chain("B")
    seq_use = pep_seq if (len(pep_seq) == len(bb) and set(pep_seq).issubset(base.VALID_AA20)) else ("A" * len(bb))
    for num, (aa, pts) in enumerate(zip(seq_use, bb, strict=True), 1):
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

    pdb_path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{pdb_path.name}.", suffix=".tmp", dir=str(pdb_path.parent))
    os.close(fd)
    try:
        st.write_pdb(tmp_name)
        os.replace(tmp_name, pdb_path)
    except BaseException:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)
        raise
    return rec_chain_names, rec_chain_seqs


def _decode_legacy_1211_raw_sequences(
    panel: str, pdb: str, L: int, valid_coords: np.ndarray
) -> tuple[list[str], list[int]]:
    """Decode exact inherited raw_sequence and zero-based source pool index for every valid 1211
    Stage 2C record (seed=42), cross-checking decoded stitch coordinates against `valid_coords`."""
    if len(valid_coords) == 0:
        return [], []
    if panel == "dev14":
        eval_npz = p0.S2C_DIR / f"derived_pools/stitch_seed_42/{pdb}_h5/stage2c_three_col.npz"
        run_dir = DEV14_1211_STEP1 / f"arms/b1_v2_rigid_body/{pdb}_h5/run"
    else:
        eval_npz = p0.NEW14_1211_BENCH / f"runs/seed_42/{pdb}_h5/stage2c_eval.npz"
        run_dir = p0.NEW14_1211_BENCH / f"runs/seed_42/{pdb}_h5"

    with np.load(eval_npz, allow_pickle=False) as ze:
        valid_mask = np.asarray(ze["agu_valid_h5"], dtype=bool)
        valid_idx = np.flatnonzero(valid_mask)
        if "cand_idx" in ze:
            pool_indices = np.asarray(ze["cand_idx"], dtype=int)[valid_idx]
        else:
            pool_indices = valid_idx

    assert len(pool_indices) == len(valid_coords), f"{pdb} 1211 valid count mismatch"

    with np.load(run_dir / "prepare/sources.npz", allow_pickle=False) as zs:
        rnames = zs["residue_names"]
        sxyz = np.asarray(zs["source_xyz"], dtype=np.float64)
    with np.load(run_dir / "stitch/pool.npz", allow_pickle=False) as zp:
        rec_geom = np.asarray(zp["record_geom"], dtype=int)
        geom_rescode = np.asarray(zp["geom_rescode"], dtype=int)
        changed_owner = np.asarray(zp["changed_owner"], dtype=int)
        changed_xyz = np.asarray(zp["changed_xyz"], dtype=np.float64)

    n_src = len(rnames)
    n_chg = len(changed_owner)
    seqs: list[str] = []
    out_pool_indices: list[int] = []
    for k, pi in enumerate(pool_indices):
        pi_int = int(pi)
        if not (0 <= pi_int < len(rec_geom)):
            raise RuntimeError(f"{pdb} 1211 pool_idx out of bounds: {pi_int} vs {len(rec_geom)}")
        g_idx = int(rec_geom[pi_int])
        if not (0 <= g_idx < len(geom_rescode)):
            raise RuntimeError(f"{pdb} 1211 geom index out of bounds: {g_idx} vs {len(geom_rescode)}")
        codes = geom_rescode[g_idx]
        if len(codes) != L:
            raise RuntimeError(f"{pdb} 1211 code length mismatch: {len(codes)} vs {L}")
        owners = np.empty(L, dtype=int)
        raw_xyz = np.empty((L, 4, 3), dtype=np.float64)
        pos = codes >= 0
        neg = ~pos
        if pos.any():
            p_idx = codes[pos]
            if int(p_idx.max()) >= n_src:
                raise RuntimeError(f"{pdb} 1211 source owner out of bounds at pool_idx={pi_int}")
            owners[pos] = p_idx
            raw_xyz[pos] = sxyz[p_idx]
        if neg.any():
            c_idx = -codes[neg] - 1
            if n_chg == 0 or int(c_idx.min()) < 0 or int(c_idx.max()) >= n_chg:
                raise RuntimeError(f"{pdb} 1211 changed index out of bounds at pool_idx={pi_int}")
            owners[neg] = changed_owner[c_idx]
            raw_xyz[neg] = changed_xyz[c_idx]
        if int(owners.min()) < 0 or int(owners.max()) >= n_src:
            raise RuntimeError(f"{pdb} 1211 decoded owner out of bounds at pool_idx={pi_int}")
        if not np.isfinite(raw_xyz).all():
            raise RuntimeError(f"{pdb} 1211 non-finite decoded coordinates at pool_idx={pi_int}")
        # Geometric alignment guard: agu local closure moves atoms well under 2.5 A
        max_atom_diff = float(np.linalg.norm(raw_xyz - valid_coords[k], axis=-1).max())
        if max_atom_diff > 2.5:
            raise RuntimeError(
                f"{pdb} 1211 record alignment failure at valid_k={k} pool_idx={pi_int}: "
                f"max_atom_diff={max_atom_diff:.3f} A"
            )
        seq = _validate_raw_sequence("".join(str(rnames[int(o)]) for o in owners), L, f"{pdb} 1211 pool_idx={pi_int}")
        seqs.append(seq)
        out_pool_indices.append(pi_int)
    return seqs, out_pool_indices


def _load_expected_p0_counts() -> dict[tuple[str, str], int]:
    out = {}
    with P0_UPSTREAM_CSV.open() as fh:
        for row in csv.DictReader(fh):
            if int(row["seed"]) == 42:
                out[(row["pdb"], row["method"])] = int(row["core_recluster_clusters"])
    return out


def _assert_prepared_parity(reps: list[dict], stages: list[str]) -> None:
    expected_p0 = _load_expected_p0_counts()
    counts = Counter((r["pdb"], r["method"]) for r in reps)
    for stg in stages:
        for _, pdb, _ in _stage_targets(stg):
            for method in ("v5", "1211"):
                exp = expected_p0[(pdb, method)]
                got = counts[(pdb, method)]
                if got != exp:
                    raise RuntimeError(
                        f"Prepared manifest mismatch for stage={stg} {pdb} {method}: "
                        f"got {got} reps, expected {exp} from P0 audit. Run --phase prepare first."
                    )


def _seam_type(n_ov: int, n_dir: int) -> str:
    if n_dir == 0 and n_ov > 0:
        return "pure_overlap"
    if n_ov == 0 and n_dir > 0:
        return "pure_direct"
    if n_ov > 0 and n_dir > 0:
        return "mixed"
    return "single_root"


def _prepare_one_target(args: tuple[str, str, int, str, dict]) -> dict:
    """Prepare all seed=42 core_recluster representatives (v5 + 1211) for one target."""
    panel, pdb, L, out_dir_str, expected_p0 = args
    out_dir = Path(out_dir_str)
    struct_dir = out_dir / "structures" / pdb
    struct_dir.mkdir(parents=True, exist_ok=True)

    bench_v5 = p0.DEV14_V5_BENCH if panel == "dev14" else p0.NEW14_V5_BENCH
    tid = f"{pdb}_h5"
    prep_root = bench_v5 / "prepared" / tid
    pdoc = read_json(prep_root / "prepare/receptor.json")
    spec = read_json(prep_root / "task_spec.json")
    receptor = pdoc["receptor"]
    rec_xyz, rec_rad, rec_ids = receptor_arrays(receptor)
    rec_tree = cKDTree(rec_xyz)
    rec_rmax = float(rec_rad.max(initial=0.0))
    epi_h5 = set(resolve_epitope(receptor, spec.get("h5_hotspots") or spec["hotspots"]))
    cfg_v5 = read_json(bench_v5 / f"runs/seed_42/{tid}/settings.json")
    physics = cfg_v5["physics"]
    frac = float(physics["vdw_fraction"])
    bb_radii = np.tile([physics["element_radii"][e] for e in ("N", "C", "C", "O")], L)
    refine_cfg = cfg_v5["refine"]

    sources_v5 = SourceLibrary.load(prep_root / "prepare/sources.npz")
    raw_v5_pool = load_pool(bench_v5 / f"runs/seed_42/{tid}/refine/pool.npz", sources_v5)
    cv5, kv5, v5_metas = p0._load_v5_valid_pool_for_seed(bench_v5, pdb, L, 42)
    v5_raw_seqs: list[str] = []
    for md in v5_metas:
        rec = raw_v5_pool[md["cand_idx"]]
        md["n_overlap"] = sum(1 for j in rec.joins if j["kind"] == "overlap")
        md["n_direct"] = sum(1 for j in rec.joins if j["kind"] == "direct")
        rseq = "".join(str(a) for a in sources_v5.names[rec.owners])
        if len(rseq) != L or not set(rseq).issubset(base.VALID_AA20):
            raise RuntimeError(f"{pdb} v5 invalid raw sequence at cand_idx={md['cand_idx']}: {rseq!r}")
        v5_raw_seqs.append(rseq)

    c12, k12 = p0._load_1211_valid_pool_for_seed(panel, pdb, L, 42)
    l12_raw_seqs, l12_pool_indices = _decode_legacy_1211_raw_sequences(panel, pdb, L, c12)

    reps = []
    coords = {}
    stg = _target_stage(panel, L)

    for method, all_c, all_k, all_m, all_rseq, all_pidx in [
        ("v5", cv5, kv5, v5_metas, v5_raw_seqs, None),
        ("1211", c12, k12, None, l12_raw_seqs, l12_pool_indices),
    ]:
        core_idx = np.flatnonzero(all_k)
        core_coords = all_c[core_idx]
        if len(core_coords) == 0:
            assert expected_p0[(pdb, method)] == 0, f"{pdb} {method}: expected {expected_p0[(pdb, method)]}, got 0"
            continue

        cl = cluster_poses(core_coords, 2.5, order=None)
        n_cl = int(cl.n_clusters)
        assert n_cl == expected_p0[(pdb, method)], f"{pdb} {method}: expected {expected_p0[(pdb, method)]}, got {n_cl}"

        labels = np.asarray(cl.labels, dtype=int)
        by_cid: dict[int, list[int]] = defaultdict(list)
        for ci_local, cid in enumerate(labels):
            by_cid[int(cid)].append(ci_local)

        rama_core_flags = [ar.annotate_rama(core_coords[i])["rama_is_he"] for i in range(len(core_coords))]

        rep_bbs = core_coords[list(cl.representative_indices)]
        if n_cl > 1:
            for a in range(n_cl - 1):
                diffs = rep_bbs[a + 1 :] - rep_bbs[a][None]
                dists = np.sqrt(np.mean(np.sum(diffs * diffs, axis=-1), axis=(-2, -1)))
                assert float(dists.min()) >= 2.5 - 1e-9, f"{pdb} {method}: rep spacing < 2.5 A!"

        for cid in range(n_cl):
            rep_local = int(cl.representative_indices[cid])
            rep_orig = int(core_idx[rep_local])
            bb = np.asarray(core_coords[rep_local], dtype=np.float64)
            raw_seq = all_rseq[rep_orig]
            h = ar.bb_hash(bb)
            rep_id = f"{method}_{pdb}_c{cid:03d}"

            flat = bb.reshape(-1, 3)
            hits = rec_tree.query_ball_point(flat, np.nextafter(frac * (bb_radii + rec_rmax), np.inf))
            f_arr = np.repeat(np.arange(len(flat)), [len(x) for x in hits])
            s_arr = np.asarray([j for x in hits for j in x], dtype=int)
            rec_cl = (
                vdw_clash_count(flat, bb_radii, vdw_fraction=frac, pairs=(f_arr, s_arr), other_xyz=rec_xyz, other_radii=rec_rad)
                if len(f_arr)
                else 0
            )
            assert rec_cl == 0, f"{rep_id}: {rec_cl} receptor clashes in v5 coordinate frame!"

            ir = evaluate_interface(bb, rec_xyz, rec_ids, epi_h5, refine_cfg, receptor_tree=rec_tree)
            rm = ar.annotate_rama(bb)
            ps = ar.annotate_psea(bb)
            mem = by_cid[cid]
            cl_he_rama_frac = float(sum(rama_core_flags[m] for m in mem) / len(mem))

            if all_m is not None:
                md = all_m[rep_orig]
                src_disp = round(float(md["src_disp_A"]), 4)
                min_src_disp = round(float(min(all_m[int(core_idx[m])]["src_disp_A"] for m in mem)), 4)
                cl_n_src = len({s for m in mem for s in all_m[int(core_idx[m])]["src_ids"]})
                n_ov = int(md["n_overlap"])
                n_dir = int(md["n_direct"])
                stype = _seam_type(n_ov, n_dir)
                cand_idx_val = int(md["cand_idx"])
            else:
                src_disp, min_src_disp, cl_n_src = None, None, None
                n_ov, n_dir, stype, cand_idx_val = None, None, "1211", int(all_pidx[rep_orig])

            pdb_p = struct_dir / f"{rep_id}.pdb"
            rec_chains, rec_chain_seqs = _export_mpnn_pdb_only(receptor, bb, raw_seq, pdb_p)

            reps.append({
                "rep_id": rep_id,
                "stage": stg,
                "panel": panel,
                "pdb": pdb,
                "length": L,
                "length_bucket": _length_bucket(L),
                "manuscript_regime": _manuscript_regime(L),
                "method": method,
                "seed": 42,
                "cluster_id": cid,
                "cluster_size_core": len(mem),
                "cand_idx": cand_idx_val,
                "bb_hash": h,
                "raw_sequence": raw_seq,
                "raw_has_cys": int("C" in raw_seq),
                "rama_class": rm["rama_class"],
                "rama_is_he": int(rm["rama_is_he"]),
                "rama_frac_H": round(float(rm["rama_frac_H"]), 4),
                "rama_frac_E": round(float(rm["rama_frac_E"]), 4),
                "cluster_he_rama_frac": round(cl_he_rama_frac, 4),
                "psea_class": ps["psea_class"],
                "psea_is_he": int(ps["psea_is_he"]),
                "psea_he_frac": round(float(ps["psea_he_frac"]), 4),
                "psea_max_he_run": int(ps["psea_max_he_run"]),
                "epitope_contact_frac": round(float(ir["epitope_contact_frac"]), 4),
                "max_disjoint_epi_pairs": int(ir["max_disjoint_epi_pairs"]),
                "src_disp_A": src_disp,
                "cluster_min_src_disp_A": min_src_disp,
                "cluster_n_distinct_sources": cl_n_src,
                "n_overlap": n_ov,
                "n_direct": n_dir,
                "seam_type": stype,
                "pdb_path": str(pdb_p),
                "rec_chains": ",".join(rec_chains),
                "rec_chain_seqs": rec_chain_seqs,
                "rec_len_total": sum(len(v) for v in rec_chain_seqs.values()),
            })
            coords[rep_id] = bb

    return {"pdb": pdb, "reps": reps, "coords": coords}


def run_prepare(out_dir: Path, stage: str = "all") -> dict:
    """Extract & verify representatives, write backbones.npz atomically BEFORE representatives.json."""
    t0 = time.perf_counter()
    meta_dir = out_dir / "_work_meta"
    meta_dir.mkdir(parents=True, exist_ok=True)
    expected_p0 = _load_expected_p0_counts()
    targets = _stage_targets(stage)
    tasks = [(pa, p, L, str(out_dir), expected_p0) for pa, p, L in targets]

    all_reps = []
    all_coords = {}
    with ProcessPoolExecutor(max_workers=min(28, len(tasks))) as ex:
        for res in ex.map(_prepare_one_target, tasks):
            all_reps.extend(res["reps"])
            all_coords.update(res["coords"])

    stages_prepped = list(STAGE_ORDER) if stage == "all" else [stage]
    rep_json = meta_dir / "representatives.json"
    bb_npz = meta_dir / "backbones.npz"
    if stage != "all" and rep_json.is_file() and bb_npz.is_file():
        old_reps = read_json(rep_json)
        old_reps = [r for r in old_reps if r["stage"] != stage]
        all_reps = old_reps + all_reps
        with np.load(bb_npz, allow_pickle=False) as oz:
            old_c = {k: np.asarray(oz[k], dtype=np.float64) for k in oz.files}
        keep_ids = {r["rep_id"] for r in all_reps}
        merged_c = {k: v for k, v in old_c.items() if k in keep_ids}
        merged_c.update(all_coords)
        all_coords = merged_c

    all_reps.sort(key=lambda r: (STAGE_ORDER.index(r["stage"]), r["panel"], r["length"], r["pdb"], r["method"], r["cluster_id"]))
    _assert_prepared_parity(all_reps, stages_prepped)

    # Atomic NPZ write BEFORE publishing representatives.json
    write_npz(bb_npz, **all_coords)
    write_json(rep_json, all_reps)

    by_stg = Counter((r["stage"], r["method"]) for r in all_reps)
    uniq_bb = len({_bb_key(r) for r in all_reps})
    uniq_raw = len({(r["pdb"], r["raw_sequence"]) for r in all_reps})
    raw_cys = sum(int(r["raw_has_cys"]) for r in all_reps)
    print(
        f"[PREPARE] stage={stage} done in {time.perf_counter()-t0:.1f}s | "
        f"total_reps={len(all_reps)} | unique_bb_hashes={uniq_bb} | "
        f"unique_raw_seqs={uniq_raw} (raw_with_cys={raw_cys}) | breakdown={dict(sorted(by_stg.items()))}",
        flush=True,
    )
    return {"total_reps": len(all_reps), "unique_bb_hashes": uniq_bb, "unique_raw_seqs": uniq_raw}


def _run_cmd(gpu: int, cmd: list[str], label: str) -> None:
    proc = subprocess.run(cmd, env={**os.environ, "CUDA_VISIBLE_DEVICES": str(gpu)}, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"{label} gpu={gpu} failed:\nSTDERR:\n{proc.stderr[-2000:]}\nSTDOUT:\n{proc.stdout[-800:]}")


def _parse_mpnn_fasta(
    fa_path: Path,
    expected_n: int,
    expected_L: int,
    rec_chains: list[str],
    rec_chain_seqs: dict[str, str],
) -> list[dict]:
    """Strict chain-ID-aware FASTA parser for LigandMPNN/ProteinMPNN output."""
    all_chains = sorted(list(rec_chains) + ["B"])
    b_idx = all_chains.index("B")
    records: list[list[str]] = []
    for line in fa_path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            records.append([line[1:], ""])
        elif line.strip() and records:
            records[-1][1] += line.strip()

    slist = []
    for header, seq in records:
        vals = dict(re.findall(r"(\w+)\s*=\s*([^,\s]+)", header))
        sid = vals.get("id", vals.get("sample"))
        if sid is None:
            continue
        parts = [p.strip() for p in seq.split(":")]
        if len(parts) != len(all_chains):
            raise ValueError(f"Chain count mismatch in {fa_path}: got {len(parts)} expected {len(all_chains)} ({all_chains})")
        for ci, cname in enumerate(all_chains):
            if cname != "B" and parts[ci] != rec_chain_seqs[cname]:
                raise ValueError(
                    f"Fixed receptor chain {cname} mutated in {fa_path}: "
                    f"len {len(parts[ci])} vs {len(rec_chain_seqs[cname])}"
                )
        idx = int(sid)
        pep = parts[b_idx]
        slist.append({"variant_id": f"s{idx:02d}", "sample_idx": idx, "sequence": pep})

    valid = _valid_mpnn_slist(slist, expected_L, num_seqs=expected_n)
    if valid is None:
        raise ValueError(f"Invalid ProteinMPNN sequences in {fa_path}: got {len(slist)} records for L={expected_L}")
    return valid


def _run_mpnn_stage(
    reps: list[dict],
    out_dir: Path,
    stage_tag: str,
    num_seqs: int = MPNN_NUM_SEQS,
    seed: int = MPNN_SEED,
) -> dict[str, list[dict]]:
    """Run unified ProteinMPNN (p@10, T=0.1, omit_AA=C) keyed strictly by `(pdb, bb_hash)`.
    Partitions ALL unique backbones of the stage deterministically before checking cache so partial
    resume never shifts per-GPU RNG positions. Each GPU shard records `shard_manifest.json` binding
    exact `(rep_id, bb_key)` order; any mismatched or incomplete shard is quarantined and replayed
    in full."""
    t0 = time.perf_counter()
    meta_dir = out_dir / "_work_meta"
    seq_json = meta_dir / "mpnn_sequences_by_hash.json"
    all_seqs: dict[str, list[dict]] = read_json(seq_json) if seq_json.is_file() else {}

    # Deduplicate ALL stage backbones by (pdb, bb_hash) in deterministic order before sharding
    unique_by_hash: dict[str, dict] = {}
    for r in sorted(reps, key=lambda x: (x["pdb"], x["bb_hash"], x["rep_id"])):
        k = _bb_key(r)
        if k not in unique_by_hash:
            unique_by_hash[k] = r
    stage_unique = list(unique_by_hash.values())

    # Validate existing entries in mpnn_sequences_by_hash.json
    valid_in_json = 0
    for r in stage_unique:
        k = _bb_key(r)
        existing = all_seqs.get(k)
        valid = _valid_mpnn_slist(existing, int(r["length"]), num_seqs=num_seqs) if existing is not None else None
        if valid is not None:
            all_seqs[k] = valid
            valid_in_json += 1
        elif k in all_seqs:
            del all_seqs[k]

    n_gpu = min(8, len(stage_unique))
    shards = [stage_unique[g::n_gpu] for g in range(n_gpu)] if n_gpu else []
    shards_needing_work = [
        (g, grp) for g, grp in enumerate(shards)
        if any(_bb_key(r) not in all_seqs for r in grp)
    ]
    print(
        f"[ProteinMPNN:{stage_tag}] total_reps={len(reps)} | unique_bb={len(stage_unique)} "
        f"| already_valid={valid_in_json} | shards_to_check={len(shards_needing_work)}/{n_gpu}",
        flush=True,
    )

    if shards_needing_work:
        mpnn_root = out_dir / "design_proteinmpnn" / stage_tag
        mpnn_root.mkdir(parents=True, exist_ok=True)

        def _worker(args: tuple[int, list[dict]]) -> dict[str, list[dict]]:
            gpu, grp = args
            if not grp:
                return {}
            gout = mpnn_root / f"gpu{gpu}"
            seqs_dir = gout / "seqs"
            manifest_path = gout / "shard_manifest.json"
            expected_manifest = [
                {"rep_id": r["rep_id"], "bb_key": _bb_key(r), "pdb_path": r["pdb_path"]}
                for r in grp
            ]

            # Reuse shard ONLY if shard_manifest.json matches exact (rep_id, bb_key) order AND all FASTAs parse
            parsed: dict[str, list[dict]] = {}
            shard_complete = seqs_dir.is_dir() and manifest_path.is_file()
            if shard_complete:
                try:
                    saved_manifest = read_json(manifest_path)
                    if saved_manifest != expected_manifest:
                        shard_complete = False
                    else:
                        for r in grp:
                            fa = seqs_dir / f"{r['rep_id']}.fa"
                            if not fa.is_file() or fa.stat().st_size == 0:
                                shard_complete = False
                                break
                            rchains = [c.strip() for c in r["rec_chains"].split(",") if c.strip()]
                            parsed[_bb_key(r)] = _parse_mpnn_fasta(
                                fa, num_seqs, int(r["length"]), rchains, r["rec_chain_seqs"]
                            )
                except Exception:
                    shard_complete = False
                    parsed = {}

            if not shard_complete:
                if gout.exists():
                    qdst = out_dir / "_quarantined_mpnn" / f"{stage_tag}_gpu{gpu}_{int(time.time())}"
                    qdst.parent.mkdir(parents=True, exist_ok=True)
                    shutil.move(str(gout), str(qdst))
                gout.mkdir(parents=True, exist_ok=True)
                jp = gout / "pdb_paths.json"
                write_json(jp, {r["pdb_path"]: "" for r in grp})
                _run_cmd(
                    gpu,
                    [
                        LMPNN_PYTHON, LMPNN_SCRIPT,
                        "--model_type", "protein_mpnn",
                        "--checkpoint_protein_mpnn", PMPNN_CKPT,
                        "--pdb_path_multi", str(jp),
                        "--out_folder", str(gout),
                        "--chains_to_design", "B",
                        "--omit_AA", "C",
                        "--batch_size", str(num_seqs),
                        "--number_of_batches", "1",
                        "--temperature", str(MPNN_TEMP),
                        "--seed", str(seed),
                        "--fasta_seq_separation", ":",
                        "--save_pdb", "0",
                        "--verbose", "0",
                    ],
                    f"ProteinMPNN-{stage_tag}-gpu{gpu}",
                )
                parsed = {}
                for r in grp:
                    fa = seqs_dir / f"{r['rep_id']}.fa"
                    if not fa.is_file():
                        raise RuntimeError(f"Missing ProteinMPNN FASTA after run: {fa}")
                    rchains = [c.strip() for c in r["rec_chains"].split(",") if c.strip()]
                    parsed[_bb_key(r)] = _parse_mpnn_fasta(
                        fa, num_seqs, int(r["length"]), rchains, r["rec_chain_seqs"]
                    )
                write_json(manifest_path, expected_manifest)
            return parsed

        with ThreadPoolExecutor(max_workers=len(shards_needing_work)) as ex:
            for res in ex.map(_worker, shards_needing_work):
                all_seqs.update(res)
        write_json(seq_json, all_seqs)
        n_ran = sum(len(grp) for _, grp in shards_needing_work)
        print(
            f"[ProteinMPNN:{stage_tag}] finalized {n_ran} backbones across {len(shards_needing_work)} shards "
            f"in {time.perf_counter()-t0:.1f}s",
            flush=True,
        )

    return all_seqs


def _verify_af3_dir(cand: Path, template: dict, seq: str) -> bool:
    if not (cand / ".complete").is_file():
        return False
    try:
        ev = [cand / "input.json"] if (cand / "input.json").is_file() else []
        v3_af3._verify(cand, ev, template, seq, base.AF3_GRID)
        return True
    except Exception:
        return False


def _collect_stage_unique_keys(reps: list[dict], all_seqs: dict[str, list[dict]]) -> tuple[list[tuple[str, str]], int, int]:
    mpnn_keys: set[tuple[str, str]] = set()
    raw_keys: set[tuple[str, str]] = set()
    for r in reps:
        L = int(r["length"])
        slist = _valid_mpnn_slist(all_seqs.get(_bb_key(r)), L, num_seqs=MPNN_NUM_SEQS)
        if slist is None:
            raise RuntimeError(f"{r['rep_id']}: missing or invalid ProteinMPNN sequences for {_bb_key(r)}")
        for item in slist:
            mpnn_keys.add((r["pdb"], item["sequence"]))
        raw_seq = _validate_raw_sequence(r.get("raw_sequence"), L, r["rep_id"])
        raw_keys.add((r["pdb"], raw_seq))
    combined = sorted(mpnn_keys | raw_keys)
    return combined, len(mpnn_keys), len(raw_keys)


def _run_af3_stage(
    reps: list[dict], all_seqs: dict[str, list[dict]], out_dir: Path, stage_tag: str
) -> dict[str, dict]:
    """Verify every cache hit via `v3_af3._verify`, quarantine corrupt own dirs, and run pending 15-model AF3."""
    t0 = time.perf_counter()
    meta_dir = out_dir / "_work_meta"
    pred_json = meta_dir / "af3_prediction_paths.json"
    pred_paths = read_json(pred_json) if pred_json.is_file() else {}

    unique_keys, n_mpnn_uniq, n_raw_uniq = _collect_stage_unique_keys(reps, all_seqs)
    pdbs = sorted({p for p, _ in unique_keys})
    templates = {pdb: base.load_canonical_template_14(pdb) for pdb in pdbs}

    own_root = out_dir / "af3_predictions"
    own_root.mkdir(parents=True, exist_ok=True)
    search_roots = [
        own_root,
        base.SHARED_AF3,
        FINAL_P10_DIR / "af3_predictions",
        DEV14_V5_RUN1 / "af3_predictions",
        DEV14_V5_DIR / "af3_predictions",
        NEW14_1211_DIR / "af3_predictions",
        NEW14_V5_AB_DIR / "af3_predictions",
    ]

    pending = []
    reused_now = 0
    quarantined = 0
    for pdb, seq in unique_keys:
        k = f"{pdb}:{seq}"
        found = None
        if k in pred_paths:
            indexed = Path(pred_paths[k]["path"])
            if _verify_af3_dir(indexed, templates[pdb], seq):
                found = (str(indexed), pred_paths[k].get("status", "reused"))
        if found is None:
            tag = "lin_" + seq.lower()
            for root in search_roots:
                cand = root / pdb / tag
                if _verify_af3_dir(cand, templates[pdb], seq):
                    found = (str(cand), "reused")
                    break
        if found:
            pred_paths[k] = {"path": found[0], "status": found[1]}
            reused_now += 1
        else:
            own_cand = own_root / pdb / ("lin_" + seq.lower())
            if own_cand.exists():
                qdst = out_dir / "_quarantined_af3" / pdb / f"{own_cand.name}_{int(time.time())}"
                qdst.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(own_cand), str(qdst))
                quarantined += 1
            pending.append((pdb, seq))

    print(
        f"[AF3:{stage_tag}] unique (pdb,seq)={len(unique_keys)} (mpnn_uniq={n_mpnn_uniq}, raw_uniq={n_raw_uniq}) "
        f"| verified_reused={reused_now} | quarantined_own={quarantined} | pending_gpu={len(pending)}",
        flush=True,
    )

    if pending:
        raw_m = read_json(base.MACHINE_JSON)
        work_dir = out_dir / "_work_af3" / stage_tag
        work_dir.mkdir(parents=True, exist_ok=True)
        shared_jax_cache = out_dir / "_work_af3" / "shared_jax_cache"
        shared_jax_cache.mkdir(parents=True, exist_ok=True)
        machine = {
            "af3_python": raw_m["af3_python"],
            "af3_root": raw_m["af3_root"],
            "model_dir": raw_m["model_dir"],
            "jax_cache_dir": str(shared_jax_cache),
        }
        worker_templates = {pdb: v3_af3._worker_template(templates[pdb], work_dir / "templates" / pdb) for pdb in pdbs}
        by_pdb = defaultdict(list)
        for pdb, seq in pending:
            by_pdb[pdb].append(seq)
            (own_root / pdb).mkdir(parents=True, exist_ok=True)

        shard_size = 16
        raw_shards = []
        for pdb, seqs in sorted(by_pdb.items()):
            rec_L = len(templates[pdb]["sequences"][0]["protein"]["sequence"])
            bucket = max(128, 64 * math.ceil((rec_L + len(seqs[0])) / 64))
            for idx_s in range(0, len(seqs), shard_size):
                chunk = seqs[idx_s : idx_s + shard_size]
                raw_shards.append((-(bucket ** 2) * len(chunk), bucket, pdb, f"{pdb}_sh{idx_s // shard_size:04d}", chunk))
        raw_shards.sort(key=lambda x: (x[0], x[2], x[3]))
        jobs = [(pdb, sh_id, chunk, worker_templates[pdb], own_root / pdb) for _, _, pdb, sh_id, chunk in raw_shards]
        print(f"[AF3:{stage_tag}] Launching {len(pending)} predictions in {len(jobs)} shards on 8x RTX 4090...", flush=True)
        v3_af3._run_persistent_shards(
            jobs, gpus=[0, 1, 2, 3, 4, 5, 6, 7], work=work_dir, cpu_threads=1,
            machine=machine, min_bucket=128, grid=base.AF3_GRID, save_input=True, source_run=str(out_dir),
        )
        for pdb, seq in pending:
            cand = own_root / pdb / ("lin_" + seq.lower())
            ev = [cand / "input.json"] if (cand / "input.json").is_file() else []
            v3_af3._verify(cand, ev, templates[pdb], seq, base.AF3_GRID)
            pred_paths[f"{pdb}:{seq}"] = {"path": str(cand), "status": "computed"}

    write_json(pred_json, pred_paths)
    print(f"[AF3:{stage_tag}] Verified {len(unique_keys)} predictions in {time.perf_counter()-t0:.1f}s", flush=True)
    return pred_paths


def _verify_and_parse_pred_worker(
    args: tuple[str, str, str, dict, str, np.ndarray, list[int], list[int]]
) -> tuple[tuple[str, str], dict]:
    pdb, seq, ppath, tpl, rseq, rbb, qi, ti = args
    p = Path(ppath)
    ev = [p / "input.json"] if (p / "input.json").is_file() else []
    v3_af3._verify(p, ev, tpl, seq, base.AF3_GRID)
    return (pdb, seq), base._parse_primary_af3(p, seq, rseq, rbb, qi, ti)


def _score_one_pred(
    des_bb: np.ndarray,
    pr: dict,
    bb_radii: np.ndarray,
    intra_pairs,
    rec_xyz: np.ndarray,
    rec_rad: np.ndarray,
    rec_tree: cKDTree,
    rec_rmax: float,
    frac: float,
) -> dict:
    pred_bb = pr["aligned_pep_bb"]
    bb_rmsd = ar.ref_bb_rmsd(des_bb, pred_bb)
    self_rmsd = ar.self_aligned_bb_rmsd(des_bb, pred_bb)
    dtor = ar.max_dtorsion_deg(des_bb, pred_bb)
    is_hit = bool(pr["plddt"] > 70.0 and pr["iptm"] > 0.70 and bb_rmsd < 2.5)
    is_hit60 = bool(is_hit and dtor < 60.0)
    is_f070 = None
    if is_hit:
        flat = pred_bb.reshape(-1, 3)
        ic = vdw_clash_count(flat, bb_radii, vdw_fraction=frac, pairs=intra_pairs)
        rc = 0
        if not ic and len(rec_rad):
            hits = rec_tree.query_ball_point(flat, np.nextafter(frac * (bb_radii + rec_rmax), np.inf))
            f_arr = np.repeat(np.arange(len(flat)), [len(h) for h in hits])
            s_arr = np.asarray([j for h in hits for j in h], dtype=int)
            if len(f_arr):
                rc = vdw_clash_count(
                    flat, bb_radii, vdw_fraction=frac, pairs=(f_arr, s_arr), other_xyz=rec_xyz, other_radii=rec_rad
                )
        is_f070 = bool(ic == 0 and rc == 0)
    return {
        "iptm": float(pr["iptm"]),
        "plddt": float(pr["plddt"]),
        "bb_rmsd_A": float(bb_rmsd),
        "self_bb_rmsd_A": float(self_rmsd),
        "dtor_deg": float(dtor),
        "hit": is_hit,
        "hit_60": is_hit60,
        "f070": is_f070,
    }


def _min_nn_rmsd(query: np.ndarray, ref_list: list[np.ndarray]) -> float:
    if not ref_list:
        return math.inf
    ref_arr = np.asarray(ref_list, dtype=np.float64)
    diff = ref_arr - query[None, :, :, :]
    rmsds = np.sqrt(np.mean(np.sum(diff * diff, axis=-1), axis=(-2, -1)))
    return float(rmsds.min())


def _offline_topk_recall(reps_sorted: list[dict], K: int, col: str = "mpnn_p10_hit60") -> tuple[int, float, int]:
    N = len(reps_sorted)
    S = sum(int(r[col]) for r in reps_sorted)
    if N == 0:
        return 0, 0.0, 0
    k = min(K, N)
    actual = sum(int(r[col]) for r in reps_sorted[:k])
    rand_exp = k * S / N
    oracle = min(K, S)
    return actual, rand_exp, oracle


def run_evaluate(out_dir: Path, stages_done: list[str], report_prefix: str = "") -> dict:
    """Verify full 15-model AF3 integrity, bb_hash consistency & P0 parity, then write 3 core CSVs + summary.json + REPORT.md."""
    if not report_prefix and set(stages_done) != set(STAGE_ORDER):
        raise ValueError(
            f"Refusing to overwrite root deliverables with partial stages {stages_done}; "
            f"pass a non-empty report_prefix for single-stage evaluation."
        )
    t0 = time.perf_counter()
    meta_dir = out_dir / "_work_meta"
    all_reps_list = read_json(meta_dir / "representatives.json")
    reps = [r for r in all_reps_list if r["stage"] in set(stages_done)]
    _assert_prepared_parity(reps, stages_done)

    all_seqs = read_json(meta_dir / "mpnn_sequences_by_hash.json")
    pred_paths = read_json(meta_dir / "af3_prediction_paths.json")
    with np.load(meta_dir / "backbones.npz", allow_pickle=False) as cz:
        all_coords = {k: np.asarray(cz[k], dtype=np.float64) for k in cz.files}

    # Verify exact coordinate-to-manifest bb_hash parity (guards against interrupted prepare writes)
    for r in reps:
        rid = r["rep_id"]
        if rid not in all_coords:
            raise RuntimeError(f"Missing backbone coordinates in backbones.npz for {rid}")
        got_h = ar.bb_hash(all_coords[rid])
        if got_h != r["bb_hash"]:
            raise RuntimeError(
                f"Coordinate/manifest bb_hash mismatch for {rid}: npz={got_h} vs json={r['bb_hash']}"
            )

    included_targets = []
    for stg in STAGE_ORDER:
        if stg in set(stages_done):
            included_targets.extend(_stage_targets(stg))

    cfg = load_config()
    physics = cfg["physics"]
    frac = float(physics["vdw_fraction"])

    rec_meta = {}
    templates = {}
    for panel, pdb, _ in included_targets:
        bench_v5 = p0.DEV14_V5_BENCH if panel == "dev14" else p0.NEW14_V5_BENCH
        receptor = read_json(bench_v5 / "prepared" / f"{pdb}_h5/prepare/receptor.json")["receptor"]
        rec_xyz, rec_rad, _ = receptor_arrays(receptor)
        rec_bb = np.array([[receptor["atoms"][r["atoms"][n]]["xyz"] for n in BACKBONE] for r in receptor["residues"]], float)
        tpl = base.load_canonical_template_14(pdb)
        templates[pdb] = tpl
        prot = tpl["sequences"][0]["protein"]
        t0_item = prot["templates"][0]
        rec_meta[pdb] = (
            prot["sequence"], rec_bb, list(t0_item["queryIndices"]), list(t0_item["templateIndices"]),
            rec_xyz, rec_rad, cKDTree(rec_xyz), float(rec_rad.max(initial=0.0)),
        )

    needed_keys, n_mpnn_uniq, n_raw_uniq = _collect_stage_unique_keys(reps, all_seqs)
    parse_tasks = []
    for pdb, seq in needed_keys:
        info = pred_paths[f"{pdb}:{seq}"]
        rseq, rbb, qi, ti, *_ = rec_meta[pdb]
        parse_tasks.append((pdb, seq, info["path"], templates[pdb], rseq, rbb, qi, ti))

    parsed_preds = {}
    with ProcessPoolExecutor(max_workers=min(48, max(1, len(parse_tasks)))) as ex:
        for k, val in ex.map(_verify_and_parse_pred_worker, parse_tasks, chunksize=max(1, len(parse_tasks) // 96)):
            parsed_preds[k] = val

    rep_rows = []
    for r in reps:
        rid = r["rep_id"]
        pdb, L = r["pdb"], int(r["length"])
        des_bb = all_coords[rid]
        _, _, _, _, rec_xyz, rec_rad, rec_tree, rec_rmax = rec_meta[pdb]
        bb_radii = np.tile([physics["element_radii"][e] for e in ("N", "C", "C", "O")], L)
        intra_pairs = backbone_nonbonded_pairs(L, cyclic=False)
        slist = _valid_mpnn_slist(all_seqs[_bb_key(r)], L, num_seqs=MPNN_NUM_SEQS)
        if slist is None:
            raise RuntimeError(f"{rid}: invalid ProteinMPNN sequence list for {_bb_key(r)}")

        # 1. Primary: ProteinMPNN (p@10)
        scored = []
        for item in slist:
            sc = _score_one_pred(
                des_bb, parsed_preds[(pdb, item["sequence"])],
                bb_radii, intra_pairs, rec_xyz, rec_rad, rec_tree, rec_rmax, frac,
            )
            sc["sample_idx"] = int(item["sample_idx"])
            scored.append(sc)

        s5 = scored[:5]
        mpnn_p1_hit = bool(scored[0]["hit"])
        mpnn_p1_hit60 = bool(scored[0]["hit_60"])
        mpnn_p5_hit = any(x["hit"] for x in s5)
        mpnn_p5_hit60 = any(x["hit_60"] for x in s5)
        mpnn_p10_hit = any(x["hit"] for x in scored)
        mpnn_p10_hit60 = any(x["hit_60"] for x in scored)
        mpnn_n_hit = sum(int(x["hit"]) for x in scored)
        mpnn_n_hit60 = sum(int(x["hit_60"]) for x in scored)
        mpnn_n_uniq = len({item["sequence"] for item in slist})

        h60s = [x for x in scored if x["hit_60"]]
        hits = [x for x in scored if x["hit"]]
        best = max(h60s or hits or scored, key=lambda x: (x["iptm"], -x["bb_rmsd_A"]))

        # 2. Reference: Stitched Native Raw (p@1)
        raw_seq = _validate_raw_sequence(r.get("raw_sequence"), L, rid)
        raw_sc = _score_one_pred(
            des_bb, parsed_preds[(pdb, raw_seq)],
            bb_radii, intra_pairs, rec_xyz, rec_rad, rec_tree, rec_rmax, frac,
        )

        rep_rows.append({
            "rep_id": rid,
            "stage": r["stage"],
            "panel": r["panel"],
            "pdb": pdb,
            "length": L,
            "length_bucket": r["length_bucket"],
            "manuscript_regime": r["manuscript_regime"],
            "method": r["method"],
            "seed": r["seed"],
            "cluster_id": r["cluster_id"],
            "cluster_size_core": r["cluster_size_core"],
            "bb_hash": r["bb_hash"],
            "rama_class": r["rama_class"],
            "rama_is_he": r["rama_is_he"],
            "rama_frac_H": r["rama_frac_H"],
            "rama_frac_E": r["rama_frac_E"],
            "cluster_he_rama_frac": r["cluster_he_rama_frac"],
            "psea_class": r["psea_class"],
            "psea_is_he": r["psea_is_he"],
            "psea_he_frac": r["psea_he_frac"],
            "psea_max_he_run": r["psea_max_he_run"],
            "epitope_contact_frac": r["epitope_contact_frac"],
            "max_disjoint_epi_pairs": r["max_disjoint_epi_pairs"],
            "src_disp_A": "" if r["src_disp_A"] is None else r["src_disp_A"],
            "cluster_min_src_disp_A": "" if r["cluster_min_src_disp_A"] is None else r["cluster_min_src_disp_A"],
            "cluster_n_distinct_sources": "" if r["cluster_n_distinct_sources"] is None else r["cluster_n_distinct_sources"],
            "n_overlap": "" if r["n_overlap"] is None else r["n_overlap"],
            "n_direct": "" if r["n_direct"] is None else r["n_direct"],
            "seam_type": r["seam_type"],
            # Primary ProteinMPNN metrics
            "mpnn_n_unique": mpnn_n_uniq,
            "mpnn_p1_hit": int(mpnn_p1_hit),
            "mpnn_p1_hit60": int(mpnn_p1_hit60),
            "mpnn_p5_hit": int(mpnn_p5_hit),
            "mpnn_p5_hit60": int(mpnn_p5_hit60),
            "mpnn_p10_hit": int(mpnn_p10_hit),
            "mpnn_p10_hit60": int(mpnn_p10_hit60),
            "mpnn_n_hit_p10": mpnn_n_hit,
            "mpnn_n_hit60_p10": mpnn_n_hit60,
            "mpnn_best_iptm": round(best["iptm"], 4),
            "mpnn_best_plddt": round(best["plddt"], 2),
            "mpnn_best_bb_rmsd_A": round(best["bb_rmsd_A"], 4),
            "mpnn_best_self_bb_rmsd_A": round(best["self_bb_rmsd_A"], 4),
            "mpnn_best_dtor_deg": round(best["dtor_deg"], 2),
            "mpnn_best_pred_full_070": "" if best["f070"] is None else int(best["f070"]),
            # Reference Raw metrics (strictly separate)
            "raw_sequence": raw_seq,
            "raw_has_cys": int(r["raw_has_cys"]),
            "raw_hit": int(raw_sc["hit"]),
            "raw_hit60": int(raw_sc["hit_60"]),
            "raw_iptm": round(raw_sc["iptm"], 4),
            "raw_plddt": round(raw_sc["plddt"], 2),
            "raw_bb_rmsd_A": round(raw_sc["bb_rmsd_A"], 4),
            "raw_self_bb_rmsd_A": round(raw_sc["self_bb_rmsd_A"], 4),
            "raw_dtor_deg": round(raw_sc["dtor_deg"], 2),
            "raw_pred_full_070": "" if raw_sc["f070"] is None else int(raw_sc["f070"]),
            # Auxiliary union diagnostic (not used for headline MPNN tables)
            "either_mpnn_or_raw_hit60": int(mpnn_p10_hit60 or raw_sc["hit_60"]),
            # Directional uniqueness (computed on primary ProteinMPNN StrictPass@10)
            "nn_other_pass_A": "",
            "nn_other_all_A": "",
            "unique_pass_vs_other_pass": 0,
            "unique_pass_vs_other_all": 0,
        })

    by_pdb_method: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in rep_rows:
        by_pdb_method[(row["pdb"], row["method"])].append(row)

    for panel, pdb, L in included_targets:
        v5_rows = by_pdb_method[(pdb, "v5")]
        l12_rows = by_pdb_method[(pdb, "1211")]
        v5_all_bbs = [all_coords[x["rep_id"]] for x in v5_rows]
        v5_pass_bbs = [all_coords[x["rep_id"]] for x in v5_rows if x["mpnn_p10_hit60"]]
        l12_all_bbs = [all_coords[x["rep_id"]] for x in l12_rows]
        l12_pass_bbs = [all_coords[x["rep_id"]] for x in l12_rows if x["mpnn_p10_hit60"]]

        for row in v5_rows:
            bb = all_coords[row["rep_id"]]
            nn_p = _min_nn_rmsd(bb, l12_pass_bbs)
            nn_a = _min_nn_rmsd(bb, l12_all_bbs)
            row["nn_other_pass_A"] = "" if math.isinf(nn_p) else round(nn_p, 4)
            row["nn_other_all_A"] = "" if math.isinf(nn_a) else round(nn_a, 4)
            if row["mpnn_p10_hit60"]:
                row["unique_pass_vs_other_pass"] = int(not (nn_p < 2.5))
                row["unique_pass_vs_other_all"] = int(not (nn_a < 2.5))

        for row in l12_rows:
            bb = all_coords[row["rep_id"]]
            nn_p = _min_nn_rmsd(bb, v5_pass_bbs)
            nn_a = _min_nn_rmsd(bb, v5_all_bbs)
            row["nn_other_pass_A"] = "" if math.isinf(nn_p) else round(nn_p, 4)
            row["nn_other_all_A"] = "" if math.isinf(nn_a) else round(nn_a, 4)
            if row["mpnn_p10_hit60"]:
                row["unique_pass_vs_other_pass"] = int(not (nn_p < 2.5))
                row["unique_pass_vs_other_all"] = int(not (nn_a < 2.5))

    target_rows = []
    for panel, pdb, L in included_targets:
        v5_r = sorted(by_pdb_method[(pdb, "v5")], key=lambda x: (-x["cluster_size_core"], x["cluster_id"]))
        l12_r = sorted(by_pdb_method[(pdb, "1211")], key=lambda x: (-x["cluster_size_core"], x["cluster_id"]))
        N_v5, N_12 = len(v5_r), len(l12_r)
        S_v5 = sum(int(x["mpnn_p10_hit60"]) for x in v5_r)
        S_12 = sum(int(x["mpnn_p10_hit60"]) for x in l12_r)
        H_v5 = sum(int(x["mpnn_p10_hit"]) for x in v5_r)
        H_12 = sum(int(x["mpnn_p10_hit"]) for x in l12_r)
        R_v5 = sum(int(x["raw_hit60"]) for x in v5_r)
        R_12 = sum(int(x["raw_hit60"]) for x in l12_r)
        r_v5 = (S_v5 / N_v5) if N_v5 > 0 else math.nan
        r_12 = (S_12 / N_12) if N_12 > 0 else math.nan

        v5_k3, v5_rand3, v5_ora3 = _offline_topk_recall(v5_r, 3)
        v5_k10, v5_rand10, v5_ora10 = _offline_topk_recall(v5_r, 10)
        l12_k3, l12_rand3, l12_ora3 = _offline_topk_recall(l12_r, 3)
        l12_k10, l12_rand10, l12_ora10 = _offline_topk_recall(l12_r, 10)

        target_rows.append({
            "stage": _target_stage(panel, L),
            "panel": panel,
            "pdb": pdb,
            "length": L,
            "length_bucket": _length_bucket(L),
            "manuscript_regime": _manuscript_regime(L),
            "N_v5": N_v5, "N_1211": N_12,
            "MPNN_Hit_v5": H_v5, "MPNN_Hit_1211": H_12,
            "S_v5": S_v5, "S_1211": S_12,
            "delta_S": S_v5 - S_12,
            "Raw_S_v5": R_v5, "Raw_S_1211": R_12,
            "rate_v5": "" if math.isnan(r_v5) else round(r_v5, 4),
            "rate_1211": "" if math.isnan(r_12) else round(r_12, 4),
            "delta_rate_common": "" if (math.isnan(r_v5) or math.isnan(r_12)) else round(r_v5 - r_12, 4),
            "v5_uniq_pass_vs_1211_pass": sum(int(x["unique_pass_vs_other_pass"]) for x in v5_r),
            "v5_uniq_pass_vs_1211_all": sum(int(x["unique_pass_vs_other_all"]) for x in v5_r),
            "1211_uniq_pass_vs_v5_pass": sum(int(x["unique_pass_vs_other_pass"]) for x in l12_r),
            "1211_uniq_pass_vs_v5_all": sum(int(x["unique_pass_vs_other_all"]) for x in l12_r),
            "v5_size_top3": v5_k3, "v5_rand_top3": round(v5_rand3, 3), "v5_oracle_top3": v5_ora3,
            "v5_size_top10": v5_k10, "v5_rand_top10": round(v5_rand10, 3), "v5_oracle_top10": v5_ora10,
            "1211_size_top3": l12_k3, "1211_rand_top3": round(l12_rand3, 3), "1211_oracle_top3": l12_ora3,
            "1211_size_top10": l12_k10, "1211_rand_top10": round(l12_rand10, 3), "1211_oracle_top10": l12_ora10,
        })

    slices: list[tuple[str, list[dict]]] = [("ALL_INCLUDED", target_rows)]
    for lb in ("L6-10", "L11-15", "L16-20"):
        sub = [t for t in target_rows if t["length_bucket"] == lb]
        if sub:
            slices.append((lb, sub))
        for pa in ("dev14", "new14"):
            sub2 = [t for t in sub if t["panel"] == pa]
            if sub2:
                slices.append((f"{lb}_{pa.upper()}", sub2))
    for mr in ("L6-12_MAIN", "L13-20_SUPPL"):
        sub = [t for t in target_rows if t["manuscript_regime"] == mr]
        if sub:
            slices.append((mr, sub))
    for pa in ("dev14", "new14"):
        sub = [t for t in target_rows if t["panel"] == pa]
        if sub:
            slices.append((f"ALL_{pa.upper()}", sub))

    slice_rows = []
    for sname, rows in slices:
        nt = len(rows)
        N_v5 = sum(t["N_v5"] for t in rows)
        N_12 = sum(t["N_1211"] for t in rows)
        S_v5 = sum(t["S_v5"] for t in rows)
        S_12 = sum(t["S_1211"] for t in rows)
        R_v5 = sum(t["Raw_S_v5"] for t in rows)
        R_12 = sum(t["Raw_S_1211"] for t in rows)
        deltas = [t["delta_S"] for t in rows]
        w = sum(1 for d in deltas if d > 0)
        ti = sum(1 for d in deltas if d == 0)
        lo = sum(1 for d in deltas if d < 0)
        cov_v5 = sum(1 for t in rows if t["S_v5"] > 0)
        cov_12 = sum(1 for t in rows if t["S_1211"] > 0)
        common = [t for t in rows if t["N_v5"] > 0 and t["N_1211"] > 0]
        mean_r_v5_comm = float(np.mean([t["rate_v5"] for t in common])) if common else math.nan
        mean_r_12_comm = float(np.mean([t["rate_1211"] for t in common])) if common else math.nan
        mean_dr_comm = float(np.mean([t["delta_rate_common"] for t in common])) if common else math.nan

        slice_rows.append({
            "slice": sname,
            "n_targets": nt,
            "v5_zero_cluster_targets": sum(1 for t in rows if t["N_v5"] == 0),
            "1211_zero_cluster_targets": sum(1 for t in rows if t["N_1211"] == 0),
            "n_common_nonzero_targets": len(common),
            "sum_N_v5": N_v5, "sum_N_1211": N_12,
            "sum_S_v5": S_v5, "sum_S_1211": S_12,
            "delta_sum_S": S_v5 - S_12,
            "median_delta_S": round(float(np.median(deltas)), 2) if deltas else 0.0,
            "paired_W_T_L": f"{w}W/{ti}T/{lo}L",
            "covered_targets_v5": cov_v5, "covered_targets_1211": cov_12,
            "pooled_rate_v5": round(S_v5 / N_v5, 4) if N_v5 > 0 else "",
            "pooled_rate_1211": round(S_12 / N_12, 4) if N_12 > 0 else "",
            "common_eq_mean_rate_v5": "" if math.isnan(mean_r_v5_comm) else round(mean_r_v5_comm, 4),
            "common_eq_mean_rate_1211": "" if math.isnan(mean_r_12_comm) else round(mean_r_12_comm, 4),
            "common_eq_mean_delta_rate": "" if math.isnan(mean_dr_comm) else round(mean_dr_comm, 4),
            "raw_sum_S_v5": R_v5, "raw_sum_S_1211": R_12,
            "raw_pooled_rate_v5": round(R_v5 / N_v5, 4) if N_v5 > 0 else "",
            "raw_pooled_rate_1211": round(R_12 / N_12, 4) if N_12 > 0 else "",
            "sum_v5_uniq_pass_vs_1211_pass": sum(t["v5_uniq_pass_vs_1211_pass"] for t in rows),
            "sum_v5_uniq_pass_vs_1211_all": sum(t["v5_uniq_pass_vs_1211_all"] for t in rows),
            "sum_1211_uniq_pass_vs_v5_pass": sum(t["1211_uniq_pass_vs_v5_pass"] for t in rows),
            "sum_1211_uniq_pass_vs_v5_all": sum(t["1211_uniq_pass_vs_v5_all"] for t in rows),
            "v5_size_top3_sum": sum(t["v5_size_top3"] for t in rows),
            "v5_rand_top3_sum": round(sum(t["v5_rand_top3"] for t in rows), 2),
            "v5_oracle_top3_sum": sum(t["v5_oracle_top3"] for t in rows),
            "v5_size_top10_sum": sum(t["v5_size_top10"] for t in rows),
            "v5_rand_top10_sum": round(sum(t["v5_rand_top10"] for t in rows), 2),
            "v5_oracle_top10_sum": sum(t["v5_oracle_top10"] for t in rows),
            "1211_size_top3_sum": sum(t["1211_size_top3"] for t in rows),
            "1211_rand_top3_sum": round(sum(t["1211_rand_top3"] for t in rows), 2),
            "1211_oracle_top3_sum": sum(t["1211_oracle_top3"] for t in rows),
            "1211_size_top10_sum": sum(t["1211_size_top10"] for t in rows),
            "1211_rand_top10_sum": round(sum(t["1211_rand_top10"] for t in rows), 2),
            "1211_oracle_top10_sum": sum(t["1211_oracle_top10"] for t in rows),
        })

    seam_summary = {}
    for lb in ("L6-10", "L11-15", "L16-20", "ALL"):
        sub = [x for x in rep_rows if x["method"] == "v5" and (lb == "ALL" or x["length_bucket"] == lb)]
        if not sub:
            continue
        seam_summary[lb] = {}
        for st in ("pure_overlap", "mixed", "pure_direct", "single_root"):
            ss = [x for x in sub if x["seam_type"] == st]
            if ss:
                s_pass = sum(int(x["mpnn_p10_hit60"]) for x in ss)
                r_pass = sum(int(x["raw_hit60"]) for x in ss)
                seam_summary[lb][st] = {
                    "N": len(ss),
                    "S_mpnn": s_pass, "rate_mpnn": round(s_pass / len(ss), 4),
                    "S_raw": r_pass, "rate_raw": round(r_pass / len(ss), 4),
                }

    def _write_csv(path: Path, rows: list[dict]) -> None:
        if not rows:
            return
        path.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
        os.close(fd)
        try:
            with open(tmp_name, "w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)
            os.replace(tmp_name, path)
        except BaseException:
            if os.path.exists(tmp_name):
                os.unlink(tmp_name)
            raise

    dest = out_dir / "stage_summaries" / report_prefix if report_prefix else out_dir
    dest.mkdir(parents=True, exist_ok=True)
    _write_csv(dest / "allcluster_representatives.csv", rep_rows)
    _write_csv(dest / "allcluster_per_target.csv", target_rows)
    _write_csv(dest / "allcluster_slice_summary.csv", slice_rows)

    summary_doc = {
        "engine_version": git_version(base.ENGINE_DIR),
        "seed": 42,
        "redesign_method": "ProteinMPNN (proteinmpnn_v_48_020.pt, T=0.1, omit_AA=C, 10 seqs, seed=42)",
        "includes_raw_reference": True,
        "stages_included": stages_done,
        "n_targets": len(included_targets),
        "n_representatives": len(rep_rows),
        "n_unique_af3_predictions": len(needed_keys),
        "n_unique_mpnn_keys": n_mpnn_uniq,
        "n_unique_raw_keys": n_raw_uniq,
        "eval_seconds": round(time.perf_counter() - t0, 2),
        "slices": slice_rows,
        "v5_seam_type_breakdown": seam_summary,
    }
    write_json(dest / "summary.json", summary_doc)

    lines = [
        f"# 全簇中心外部一致性评测报告（`ProteinMPNN p@10` 主口径 + `Raw p@1` 参考，`seed=42`，阶段：`{', '.join(stages_done)}`）",
        "",
        f"- **引擎版本**：`{summary_doc['engine_version']['commit']}`（`dirty={summary_doc['engine_version']['dirty']}`），统一 `cluster_poses(core, 2.5 Å, order=None)` 首成员代表。",
        f"- **统一下游标准**：`ProteinMPNN`（`proteinmpnn_v_48_020.pt`, `T=0.1`, `omit_AA=C`, `10` 条序列, `seed=42`）+ 独立记录每簇 `1` 条拼接原生 `Raw` 序列；`15`-模型 AF3 受体级唯一序列去重。",
        f"- **评测规模**：`{len(included_targets)}` 靶点，`{len(rep_rows)}` 个簇代表，`{len(needed_keys)}` 条唯一 AF3 预测（MPNN 唯一 `{n_mpnn_uniq}`，Raw 唯一 `{n_raw_uniq}`；解析耗时 `{summary_doc['eval_seconds']} s`）。",
        "",
        "## 一、主口径分层汇总（`ProteinMPNN StrictPass@10`）与 `Raw p@1` 独立对照",
        "",
        "| 切片 (靶数) | `N (1211→v5)` | `MPNN ΣS (1211→v5)` | `ΔΣS` / 中位 / 胜平负 | 达标靶 (`1211→v5`) | 共同靶等权 `S/N (1211→v5, Δ)` | `Raw ΣS (1211→v5)` | 独有通过 vs 对方全簇代表 (`v5 / 1211`) | `v5` 离线 `Top-3 / Top-10` (随机 / 上限) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for s in slice_rows:
        comm_str = (
            f"{100*s['common_eq_mean_rate_1211']:.1f}%→{100*s['common_eq_mean_rate_v5']:.1f}% "
            f"({100*s['common_eq_mean_delta_rate']:+.1f}pp, n={s['n_common_nonzero_targets']})"
            if s["n_common_nonzero_targets"] > 0 else "N/A"
        )
        lines.append(
            f"| `{s['slice']}` ({s['n_targets']}) | {s['sum_N_1211']}→{s['sum_N_v5']} | "
            f"**{s['sum_S_1211']}→{s['sum_S_v5']}** | {s['delta_sum_S']:+d} / {s['median_delta_S']:+.1f} / {s['paired_W_T_L']} | "
            f"{s['covered_targets_1211']}→{s['covered_targets_v5']} | {comm_str} | "
            f"{s['raw_sum_S_1211']}→{s['raw_sum_S_v5']} | "
            f"{s['sum_v5_uniq_pass_vs_1211_all']} / {s['sum_1211_uniq_pass_vs_v5_all']} | "
            f"{s['v5_size_top3_sum']} ({s['v5_rand_top3_sum']}/{s['v5_oracle_top3_sum']}) / "
            f"{s['v5_size_top10_sum']} ({s['v5_rand_top10_sum']}/{s['v5_oracle_top10_sum']}) |"
        )

    lines += [
        "",
        "## 二、`v5` 全簇按接缝类型通过率（`MPNN StrictPass@10` / `Raw StrictPass@1`）",
        "",
        "| 长度段 | `pure_overlap` | `mixed` | `pure_direct` | `single_root` |",
        "| :--- | :---: | :---: | :---: | :---: |",
    ]
    for lb, d in seam_summary.items():
        def _fmt(k):
            if k not in d:
                return "—"
            x = d[k]
            return f"{x['S_mpnn']}/{x['N']} ({100*x['rate_mpnn']:.1f}%) / Raw {x['S_raw']}/{x['N']}"
        lines.append(f"| `{lb}` | {_fmt('pure_overlap')} | {_fmt('mixed')} | {_fmt('pure_direct')} | {_fmt('single_root')} |")

    lines += [
        "",
        "## 三、逐靶明细（主口径 `MPNN StrictPass@10`，附 `Raw`）",
        "",
        "| 靶点 (`panel`, `L`) | `N (1211→v5)` | `MPNN S (1211→v5, Δ)` | `S/N (1211→v5)` | `Raw S (1211→v5)` | `v5` 独有 (`vs pass / vs all`) | `1211` 独有 (`vs pass / vs all`) | `v5` 离线 Top-3 / Top-10 (上限) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for t in target_rows:
        r12 = f"{100*t['rate_1211']:.1f}%" if t["rate_1211"] != "" else "—"
        rv5 = f"{100*t['rate_v5']:.1f}%" if t["rate_v5"] != "" else "—"
        lines.append(
            f"| `{t['pdb']}` ({t['panel']}, L={t['length']}) | {t['N_1211']}→{t['N_v5']} | "
            f"{t['S_1211']}→{t['S_v5']} ({t['delta_S']:+d}) | {r12}→{rv5} | "
            f"{t['Raw_S_1211']}→{t['Raw_S_v5']} | "
            f"{t['v5_uniq_pass_vs_1211_pass']} / {t['v5_uniq_pass_vs_1211_all']} | "
            f"{t['1211_uniq_pass_vs_v5_pass']} / {t['1211_uniq_pass_vs_v5_all']} | "
            f"{t['v5_size_top3']} ({t['v5_oracle_top3']}) / {t['v5_size_top10']} ({t['v5_oracle_top10']}) |"
        )

    fd, tmp_md = tempfile.mkstemp(prefix=".REPORT.md.", suffix=".tmp", dir=str(dest))
    os.close(fd)
    try:
        Path(tmp_md).write_text("\n".join(lines) + "\n", encoding="utf-8")
        os.replace(tmp_md, dest / "REPORT.md")
    except BaseException:
        if os.path.exists(tmp_md):
            os.unlink(tmp_md)
        raise
    print(f"[EVALUATE:{report_prefix or 'FINAL'}] Wrote {dest / 'REPORT.md'} in {time.perf_counter()-t0:.1f}s", flush=True)
    return summary_doc


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--stage", choices=["all", *STAGE_ORDER], default="all")
    ap.add_argument("--phase", choices=["prepare", "design", "run", "evaluate", "full"], default="full")
    args = ap.parse_args()
    out_dir = args.out
    out_dir.mkdir(parents=True, exist_ok=True)

    with _exclusive_out_lock(out_dir):
        if args.phase == "prepare":
            run_prepare(out_dir, stage=args.stage)
            return

        stages_to_run = list(STAGE_ORDER) if args.stage == "all" else [args.stage]

        if args.phase == "evaluate":
            prefix = "" if set(stages_to_run) == set(STAGE_ORDER) else args.stage
            run_evaluate(out_dir, stages_to_run, report_prefix=prefix)
            return

        if args.phase == "full":
            run_prepare(out_dir, stage=args.stage)

        all_reps = read_json(out_dir / "_work_meta/representatives.json")
        _assert_prepared_parity(all_reps, stages_to_run)
        selected_reps = [r for r in all_reps if r["stage"] in set(stages_to_run)]

        # 1. Run ProteinMPNN upfront across ALL requested stages (fast, deterministic per-stage shards)
        t_mpnn = time.perf_counter()
        all_seqs: dict[str, list[dict]] = {}
        for stg in stages_to_run:
            stg_reps = [r for r in selected_reps if r["stage"] == stg]
            all_seqs = _run_mpnn_stage(stg_reps, out_dir, stage_tag=stg, num_seqs=MPNN_NUM_SEQS, seed=MPNN_SEED)
        print(
            f"[ProteinMPNN:ALL] Finished all {len(stages_to_run)} stages ({len(selected_reps)} reps) "
            f"in {time.perf_counter()-t_mpnn:.1f}s",
            flush=True,
        )

        if args.phase == "design":
            return

        # 2. Run ONE unified 8-GPU persistent AF3 pool across ALL requested stages globally
        run_tag = "all28" if set(stages_to_run) == set(STAGE_ORDER) else args.stage
        print(
            f"\n========== UNIFIED AF3 ({run_tag}): {len(selected_reps)} cluster representatives ==========",
            flush=True,
        )
        _run_af3_stage(selected_reps, all_seqs, out_dir, stage_tag=run_tag)

        # 3. Write per-stage reports, and publish combined root deliverables ONLY when all 5 stages are complete
        for stg in stages_to_run:
            run_evaluate(out_dir, [stg], report_prefix=stg)

        if set(stages_to_run) == set(STAGE_ORDER):
            run_evaluate(out_dir, list(STAGE_ORDER), report_prefix="")
            shutil.rmtree(out_dir / "_work_af3" / "shared_jax_cache", ignore_errors=True)
            print("[ALL DONE] Cleaned shared_jax_cache; final ALL-28 root report ready.", flush=True)


if __name__ == "__main__":
    main()
