#!/usr/bin/env python3
"""Shared CPU-verified, disk-safe, resumable utilities for Plan 05 E9 and E10 pipelines.

Strictly read-only with respect to method_development/rfdscreening/fragment_stitch/engine/ and
all historical run / AF3 cache directories.
"""
from __future__ import annotations

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import experiment_paths as paths

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from datetime import datetime, timezone
import gzip
import importlib.util
import io
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import time
from typing import Any

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

THREAD_ENV = {
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
    "PYTHONDONTWRITEBYTECODE": "1",
}

REPO = paths.REPO
V3_ROOT = paths.ENGINE
V3_SRC = V3_ROOT / "src"
V3_RUN_SCRIPT = V3_ROOT / "scripts/run.py"
V3_PRESET = V3_ROOT / "presets/linear_production_v3.json"
V3_PYTHON = (Path.home() / 'work/NCpep/test/fragPDB/.venv/bin/python')
BENCH_SCRIPTS = REPO / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model"
DIRECT_BASELINE_CODE = paths.CODE
HIST_DIRECT_RUN = paths.DIRECT
E0E2_EVAL_RUN = paths.EQUAL
RFD4_8MER_ROOT = REPO / "runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_linear_8mer_bb_ca_tsr_k16"
HOTSPOTS_MAP_20261123 = REPO / "runs/rfdscreening/bbscreening_benchmark/shared/20261123_rfd4_tsr_k1_linear/inputs/hotspots_mapping.csv"
DPEP_AF3_ROOT = (Path.home() / 'work/Dpep_benchmark/01_structure_prediction/models/af2_vs_af3/outputs/full/af3_official/target_native_peptide')
RFD4_ROOT = (Path.home() / 'install/RFdiffusion4-proteina')
RFD4_SCRIPT = RFD4_ROOT / "run.sh"
RFD4_CKPT = RFD4_ROOT / ".cache/huggingface/hub/models--nvidia--RFD4-Proteina/snapshots/a06e2509c7033b010fc43614e9fd840303588502"
AF3_PYTHON = str(Path.home() / 'miniforge3/envs/alphafold3/bin/python')
MACHINE_JSON = REPO / "configs/machine.json"

STANDARD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
TOP_K = 100
MIN_DYNAMIC_CAP = 10
CLUSTER_RADIUS_A = 2.5
SENSITIVITY_CLUSTER_RADIUS_A = 2.0

# Read-only historical AF3 caches in priority order (NEVER mutated).
READONLY_AF3_CACHE_ROOTS: tuple[Path, ...] = (
    paths.prediction_cache(paths.EQUAL),
    paths.SHARED / "af3",
    paths.DIRECT / "af3_pool",
    paths.AF3 / "v2_wave_b_22_23_25/af3",
    paths.AF3 / "v2_plan27_stage2_blind/af3",
    paths.AF3 / "v2_plan21_seq_design_paired/af3",
)

# Configurable E2 selection modes -> exact paired (stitch_arm, direct_arm) contract.
SELECTION_MODES: dict[str, dict[str, str]] = {
    "sbb_global": {
        "stitch_arm": "v3_sbb_global",
        "direct_arm": "direct_epcov_global",
        "description": "V3 S_BB_soft global top-K vs Direct epcov global top-K",
    },
    "epcov_global": {
        "stitch_arm": "v3_epcov_global",
        "direct_arm": "direct_epcov_global",
        "description": "Common epcov global top-K on both V3 and Direct",
    },
    "epcov_cap": {
        "stitch_arm": "v3_epcov_cap",
        "direct_arm": "direct_epcov_cap",
        "description": "Common epcov with shared dynamic cluster cap m_t",
    },
    "sbb_cap": {
        "stitch_arm": "v3_sbb_cap",
        "direct_arm": "direct_epcov_cap",
        "description": "V3 S_BB_soft with shared dynamic m_t vs Direct epcov with shared m_t",
    },
    "sbb_cap10_self": {
        "stitch_arm": "v3_sbb_cap10_self",
        "direct_arm": "direct_epcov_cap10_self",
        "description": "V3 S_BB_soft self cap=10 (backfill) vs Direct epcov self cap=10 (backfill)",
    },
    "epcov_cap10_self": {
        "stitch_arm": "v3_epcov_cap10_self",
        "direct_arm": "direct_epcov_cap10_self",
        "description": "Common epcov self cap=10 (backfill) on both V3 and Direct",
    },
    "sbb_quota80": {
        "stitch_arm": "v3_sbb_quota80",
        "direct_arm": "direct_epcov_cap",
        "description": "V3 S_BB_soft quota 80/20 vs Direct epcov shared dynamic cap m_t",
    },
}

for _p in (str(V3_SRC), str(BENCH_SCRIPTS)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import gemmi  # noqa: E402
import numpy as np  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

from fragment_stitch_v3.evaluate.metrics import (  # noqa: E402
    OUTCOMES,
    _align_to_reference,
    _model_backbones,
    _reference,
    classify_outcome,
    classify_wrong_pose_mechanism,
    compute_sequence_features,
    decompose_pose_geometry,
    select_primary,
)
from fragment_stitch_v3.evaluate.predictors import af3 as v3_af3  # noqa: E402
from fragment_stitch_v3.prepare.structures import (  # noqa: E402
    AA1,
    AA3_TO_AA1,
    BACKBONE,
    fit_receptor_backbone,
    make_mmcif_document,
    read_model_file,
    read_structure,
    receptor_arrays,
    resolve_epitope,
)
from fragment_stitch_v3.score.backbone import (  # noqa: E402
    epitope_coverage,
    strict_audit as v3_strict_audit,
)
from fragment_stitch_v3.score.selection import resolve_dynamic_cluster_cap  # noqa: E402
from fragment_stitch_v3.stitch.geometry import (  # noqa: E402
    backbone_vdw_audit,
    resolve_geometry_settings,
    validate_backbone,
    virtual_cb,
)


def set_cpu_only_env() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    for k, v in THREAD_ENV.items():
        os.environ[k] = v


def parse_gpus(raw: str) -> list[int]:
    gpus = [int(x.strip()) for x in raw.split(",") if x.strip()]
    if not gpus or len(set(gpus)) != len(gpus) or any(g < 0 for g in gpus):
        raise ValueError(f"Invalid --gpus specification: {raw!r}")
    return gpus


def write_json_atomic(path: Path, payload: Any, *, gz: bool = False) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = (json.dumps(payload, indent=None if gz else 2, ensure_ascii=True, allow_nan=False) + "\n").encode("utf-8")
    data = gzip.compress(raw, mtime=0) if gz else raw
    fd, tmp_name = tempfile.mkstemp(prefix="." + path.name + ".", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(data)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    finally:
        Path(tmp_name).unlink(missing_ok=True)


def write_text_atomic(path: Path, text: str) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix="." + path.name + ".", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    finally:
        Path(tmp_name).unlink(missing_ok=True)


def write_csv_atomic(
    path: Path,
    rows: list[dict[str, Any]],
    fieldnames: list[str] | tuple[str, ...],
    *,
    gz: bool = False,
) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    buf = io.StringIO(newline="")
    writer = csv.DictWriter(buf, fieldnames=list(fieldnames), extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    raw = buf.getvalue().encode("utf-8")
    data = gzip.compress(raw, mtime=0) if gz else raw
    fd, tmp_name = tempfile.mkstemp(prefix="." + path.name + ".", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(data)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    finally:
        Path(tmp_name).unlink(missing_ok=True)


def save_npz_atomic(path: Path, **arrays: Any) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix="." + path.name + ".", suffix=".npz", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as fh:
            np.savez_compressed(fh, **arrays)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    finally:
        Path(tmp_name).unlink(missing_ok=True)


def dir_size_mb(path: Path) -> float:
    if not path.exists():
        return 0.0
    return round(sum(p.stat().st_size for p in path.rglob("*") if p.is_file()) / (1024.0 * 1024.0), 2)


def load_native_rfd4_module():
    spec = importlib.util.spec_from_file_location("bench_native_rfd4", BENCH_SCRIPTS / "1_run_rfd4.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_rfd4_base_settings() -> dict[str, Any]:
    return json.loads((DIRECT_BASELINE_CODE / "settings.json").read_text(encoding="utf-8"))


def build_rfd4_command(
    native_rfd4,
    base_settings: dict[str, Any],
    spec_path: Path,
    out_dir: Path,
    hydra_dir: Path,
    *,
    total_length: int,
    batch_size: int,
    num_replicates: int,
    seed: int,
    run_name: str,
) -> list[str]:
    settings = dict(base_settings)
    settings["seed"] = int(seed)
    settings["samples_per_hotspot"] = int(num_replicates)
    cmd = native_rfd4.build_command(
        settings,
        str(spec_path.resolve()),
        str(out_dir.resolve()),
        total_length=int(total_length),
        batch_size=int(batch_size),
    )
    cmd = [p for p in cmd if not p.startswith("hydra.run.dir=")]
    cmd += [
        f"hydra.run.dir={hydra_dir.resolve()}",
        "skip_existing=false",
        f"run_name_={run_name}",
    ]
    return cmd


def run_rfd4_shard_with_oom_fallback(
    native_rfd4,
    base_settings: dict[str, Any],
    spec_path: Path,
    shard_dir: Path,
    *,
    total_length: int,
    initial_batch_size: int,
    num_replicates: int,
    expected_total_files: int,
    file_glob: str,
    seed: int,
    run_name: str,
    gpu: int,
    torch_cache_root: Path,
    resume_verify_fn=None,
) -> dict[str, Any]:
    """Run one RFD4 shard on a single GPU with resume, OOM bs fallback, and immediate Hydra cleanup."""
    exec_json = shard_dir / "execution.json"
    out_dir = shard_dir / "outputs"

    def preserve_attempt():
        # Keep partial scientific outputs and failure logs outside the new attempt's glob.
        if shard_dir.exists():
            archive = torch_cache_root.parent / "_incomplete_rfd4" / f"{run_name}_{time.time_ns()}"
            archive.parent.mkdir(parents=True, exist_ok=True)
            shard_dir.rename(archive)

    if exec_json.is_file():
        prev = json.loads(exec_json.read_text(encoding="utf-8"))
        if (prev.get("exit_code") == 0 and prev.get("generated_files") == expected_total_files
                and prev.get("seed") == seed and prev.get("num_replicates") == num_replicates
                and prev.get("run_name") == run_name):
            files = sorted(out_dir.rglob(file_glob))
            if len(files) == expected_total_files and (resume_verify_fn is None or resume_verify_fn(files)):
                shutil.rmtree(shard_dir / "hydra", ignore_errors=True)
                return {**prev, "resumed_skipped": True}
        preserve_attempt()
    elif shard_dir.exists():
        preserve_attempt()

    candidate_bs = [b for b in (initial_batch_size, 20, 10, 5, 2, 1) if b <= initial_batch_size and num_replicates % b == 0]
    candidate_bs = list(dict.fromkeys(candidate_bs))
    if not candidate_bs:
        raise ValueError(f"No valid batch size dividing {num_replicates} <= {initial_batch_size}")

    for bs in candidate_bs:
        shard_dir.mkdir(parents=True, exist_ok=True)
        out_dir.mkdir(parents=True, exist_ok=True)
        hydra_dir = shard_dir / "hydra"
        cmd = build_rfd4_command(
            native_rfd4,
            base_settings,
            spec_path,
            out_dir,
            hydra_dir,
            total_length=total_length,
            batch_size=bs,
            num_replicates=num_replicates,
            seed=seed,
            run_name=run_name,
        )
        env = {
            **os.environ,
            **THREAD_ENV,
            "CUDA_VISIBLE_DEVICES": str(gpu),
            "TORCHINDUCTOR_CACHE_DIR": str((torch_cache_root / f"torch_gpu{gpu}").resolve()),
        }
        t0 = time.monotonic()
        started = datetime.now(timezone.utc).isoformat()
        peak_mib = 0
        log_path = shard_dir / "stdout.log"
        with log_path.open("w", encoding="utf-8") as logf:
            proc = subprocess.Popen(cmd, cwd=str(RFD4_ROOT), env=env, stdout=logf, stderr=subprocess.STDOUT)
            while True:
                q = subprocess.run(
                    ["nvidia-smi", "-i", str(gpu), "--query-gpu=memory.used", "--format=csv,noheader,nounits"],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                if q.returncode == 0 and q.stdout.strip().isdigit():
                    peak_mib = max(peak_mib, int(q.stdout.strip()))
                try:
                    code = proc.wait(timeout=2)
                    break
                except subprocess.TimeoutExpired:
                    pass
        secs = time.monotonic() - t0
        if code != 0:
            log_text = log_path.read_text(encoding="utf-8", errors="ignore")
            is_oom = "OutOfMemoryError" in log_text or "CUDA out of memory" in log_text
            if is_oom and bs != candidate_bs[-1]:
                preserve_attempt()
                continue
            raise RuntimeError(f"RFD4 shard {run_name} failed (rc={code}, bs={bs}, gpu={gpu}): {log_path}")

        files = sorted(out_dir.rglob(file_glob))
        if len(files) != expected_total_files or (resume_verify_fn is not None and not resume_verify_fn(files)):
            raise ValueError(
                f"RFD4 shard {run_name} output verification failed: got {len(files)} expected {expected_total_files}"
            )
        shutil.rmtree(hydra_dir, ignore_errors=True)
        rec = {
            "run_name": run_name,
            "seed": int(seed),
            "gpu": int(gpu),
            "batch_size": int(bs),
            "num_replicates": int(num_replicates),
            "generated_files": len(files),
            "exit_code": int(code),
            "wall_seconds": round(secs, 2),
            "samples_per_second": round(len(files) / max(secs, 1e-6), 4),
            "peak_gpu_memory_MiB": int(peak_mib),
            "started": started,
            "finished": datetime.now(timezone.utc).isoformat(),
            "output_directory": str(out_dir.resolve()),
            "resumed_skipped": False,
        }
        write_json_atomic(exec_json, rec)
        return rec
    raise RuntimeError(f"Exhausted all batch sizes for {run_name}")


def materialize_cropped_receptor_cif(
    pdb: str,
    source_cif: Path,
    retained_ranges: str,
    out_cif: Path,
) -> tuple[Path, list[dict[str, Any]], float]:
    """Write cropped chain-A receptor CIF using exact RFD4 output_residue numbering.

    Single-segment crops use contiguous 1..L_crop numbering (matching RFD4 contig output);
    multi-segment crops preserve native source_index numbering (matching annotated CIF output).
    """
    native = load_native_rfd4_module()
    ranges = native.parse_ranges(retained_ranges)
    multi_seg = len(ranges) > 1
    source_indices = [i for start, end in ranges for i in range(start, end + 1)]

    st = gemmi.read_structure(str(source_cif))
    src_chain = st[0]["A"]
    full_res = [r for r in src_chain if r.name in AA3_TO_AA1]
    if max(source_indices) > len(full_res):
        raise ValueError(f"{pdb}: retained_ranges {retained_ranges} exceeds receptor length {len(full_res)}")

    new_st = gemmi.Structure()
    new_st.name = pdb
    new_st.cell = st.cell
    new_st.spacegroup_hm = st.spacegroup_hm
    model = gemmi.Model("1")
    chain_a = gemmi.Chain("A")
    mapping: list[dict[str, Any]] = []
    expected_bb = []

    for out_idx, src_idx in enumerate(source_indices, start=1):
        orig_res = full_res[src_idx - 1]
        out_num = src_idx if multi_seg else out_idx
        cloned = orig_res.clone()
        cloned.seqid = gemmi.SeqId(out_num, " ")
        chain_a.add_residue(cloned)
        mapping.append({
            "source_index": src_idx,
            "output_chain": "A",
            "output_residue": out_num,
            "output_insertion_code": "",
        })
        expected_bb.append([list(orig_res.find_atom(a, "*").pos) for a in BACKBONE])

    model.add_chain(chain_a)
    new_st.add_model(model)
    doc = make_mmcif_document(new_st)
    write_text_atomic(out_cif, doc.as_string())

    # Verify written CIF via V3 read_structure
    parsed = read_structure(out_cif, ["A"], model=0)
    if len(parsed["residues"]) != len(source_indices):
        raise AssertionError(f"{pdb}: materialized receptor length {len(parsed['residues'])} != {len(source_indices)}")
    parsed_bb = np.asarray(
        [[parsed["atoms"][r["atoms"][a]]["xyz"] for a in BACKBONE] for r in parsed["residues"]],
        dtype=np.float64,
    )
    max_diff = float(np.max(np.abs(parsed_bb - np.asarray(expected_bb, dtype=np.float64))))
    if max_diff > 1e-4:
        raise AssertionError(f"{pdb}: materialized receptor drift {max_diff:.6f} A > 1e-4 A")
    return out_cif, mapping, max_diff


# ---------------------------------------------------------------------------
# Strict-0.70 Direct RFD4 CIF Auditing (CPU parallel, V3 geometry parity)
# ---------------------------------------------------------------------------

def _audit_direct_cif_chunk(
    args: tuple[str, int, str, list[int], list[tuple[int, int, str, str]]],
) -> list[dict[str, Any]]:
    """Audit a chunk of Direct RFD4 CIFs against the unified materialized reference receptor."""
    pdb, target_length, rec_cif_str, hotspot_out_nums, items = args
    receptor = read_structure(Path(rec_cif_str), ["A"], model=0)
    rec_xyz, rec_radii, rec_ids = receptor_arrays(receptor)
    rec_tree = cKDTree(rec_xyz)
    epi_indices = resolve_epitope(
        receptor, [{"chain": "A", "residue": int(n), "insertion_code": ""} for n in hotspot_out_nums]
    )
    epi_mask = np.isin(rec_ids, list(epi_indices))
    site_tree = cKDTree(rec_xyz[epi_mask])
    geom_settings = resolve_geometry_settings({"backbone_vdw_fraction": 0.70, "one_four_rule": "full_0p70_vdw"})
    if geom_settings["backbone_vdw_fraction"] != 0.70:
        raise AssertionError("Direct audit requires backbone_vdw_fraction == 0.70")

    ref_residues = receptor["residues"]
    ref_lookup = {(r["number"], r["insertion_code"]): i for i, r in enumerate(ref_residues)}

    out = []
    for cand_idx, gen_idx, source_wave, path_str in items:
        row: dict[str, Any] = {
            "pdb": pdb,
            "cand_idx": int(cand_idx),
            "generation_index": int(gen_idx),
            "source_wave": source_wave,
            "source_path": path_str,
            "valid": False,
            "reason": "unreadable",
            "sequence": "",
            "contains_cys": False,
            "readable_backbone": False,
            "receptor_fit_rmsd_A": None,
            "epitope_min_distance_A": None,
            "audit_n_bb_rec_below_070": 0,
            "audit_n_bb_intra_below_070": 0,
        }
        aligned_bb = None
        try:
            path = paths.stored_path(path_str)
            st = read_model_file(path)
            if len(st) != 1:
                raise ValueError("ambiguous_model")
            model = st[0]
            rec = read_structure(path, ["A"], model=0, protein_only=True, structure=st)
            if len(rec["residues"]) != len(ref_residues):
                raise ValueError(f"incorrect_receptor_length:{len(rec['residues'])}")

            pep_chains = [
                c.name for c in model
                if c.name != "A" and any(r.name in AA3_TO_AA1 for r in c)
            ]
            if len(pep_chains) != 1:
                raise ValueError(f"ambiguous_peptide_chain:{pep_chains}")
            pep = read_structure(path, [pep_chains[0]], model=0, protein_only=False, structure=st)
            if len(pep["residues"]) != target_length:
                raise ValueError(f"incorrect_peptide_length:{len(pep['residues'])}")

            moving_bb, fixed_bb = [], []
            for r in rec["residues"]:
                key = (r["number"], r["insertion_code"])
                if key not in ref_lookup:
                    raise ValueError("missing_mapped_receptor_residue")
                ref_r = ref_residues[ref_lookup[key]]
                if r["name"] != ref_r["name"]:
                    raise ValueError("receptor_identity_mismatch")
                for atom in BACKBONE:
                    moving_bb.append(rec["atoms"][r["atoms"][atom]]["xyz"])
                    fixed_bb.append(receptor["atoms"][ref_r["atoms"][atom]]["xyz"])
            rot, shift, fit_rmsd, _ = fit_receptor_backbone(moving_bb, fixed_bb)
            row["receptor_fit_rmsd_A"] = round(float(fit_rmsd), 6)

            names = [r["name"] for r in pep["residues"]]
            if any(n not in AA1 or not set(BACKBONE) <= r["atoms"].keys() for n, r in zip(names, pep["residues"])):
                raise ValueError("incomplete_or_nonstandard_peptide")
            seq = "".join(AA1[n] for n in names)
            row["sequence"] = seq
            row["contains_cys"] = "C" in seq

            raw_bb = np.asarray(
                [[pep["atoms"][r["atoms"][a]]["xyz"] for a in BACKBONE] for r in pep["residues"]],
                dtype=np.float64,
            )
            aligned_bb = raw_bb @ rot + shift
            if not np.isfinite(aligned_bb).all():
                raise ValueError("nonfinite_backbone")
            row["readable_backbone"] = True

            valid, reason = validate_backbone(
                aligned_bb,
                rec_tree,
                False,
                geom_settings,
                trans_junction_indices=(),
                receptor_radii=rec_radii,
            )
            epi_dist = float(site_tree.query(aligned_bb.reshape(-1, 3))[0].min())
            row["epitope_min_distance_A"] = round(epi_dist, 6)
            if valid and epi_dist > 5.0:
                valid, reason = False, "no_declared_epitope_contact"
            if valid and not set(seq) <= STANDARD_AA:
                valid, reason = False, "nonstandard_sequence"
            if valid:
                rep = backbone_vdw_audit(aligned_bb, rec_tree, rec_radii, cyclic=False, fraction=0.70)
                row["audit_n_bb_rec_below_070"] = int(rep["n_bb_rec_below_070"])
                row["audit_n_bb_intra_below_070"] = int(rep["n_bb_intra_below_070"])
                if rep["n_bb_rec_below_070"] > 0 or rep["n_bb_intra_below_070"] > 0:
                    valid, reason = False, "vdw_070_audit_violation"
            row["valid"] = bool(valid)
            row["reason"] = str(reason)
        except Exception as exc:
            row["valid"] = False
            row["reason"] = str(exc) if isinstance(exc, ValueError) else f"{type(exc).__name__}: {exc}"
        out.append({"row": row, "backbone": aligned_bb})
    return out


def compute_c5_cbeta8(
    backbones: np.ndarray,
    rec_xyz: np.ndarray,
    rec_ids: np.ndarray,
    epitope_ids: set[int],
) -> tuple[np.ndarray, np.ndarray]:
    n = len(backbones)
    if n == 0:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.float64)
    tree = cKDTree(np.asarray(rec_xyz, dtype=np.float64).reshape(-1, 3), copy_data=True)
    ids = np.asarray(rec_ids)
    allowed = frozenset(epitope_ids)
    c5 = np.zeros(n, dtype=np.float64)
    cb8 = np.zeros(n, dtype=np.float64)
    for i in range(n):
        xyz = backbones[i]
        c5[i] = epitope_coverage(xyz.reshape(-1, 3), tree, ids, allowed, cutoff_A=5.0)
        cb8[i] = epitope_coverage(virtual_cb(xyz), tree, ids, allowed, cutoff_A=8.0)
    return c5, cb8


def audit_and_compact_direct_pool(
    pdb: str,
    target_length: int,
    rec_cif: Path,
    hotspot_out_nums: list[int],
    indexed_files: list[tuple[int, int, str, Path]],
    out_dir: Path,
    *,
    cpu_workers: int = 16,
) -> dict[str, Any]:
    """Audit all Direct RFD4 CIFs, compute C5/Cbeta8, and write compact pool_direct.npz + audit.json."""
    t0 = time.monotonic()
    items = [(ci, gi, wave, str(p.resolve())) for ci, gi, wave, p in indexed_files]
    chunk_size = 40
    chunks = [
        (pdb, target_length, str(rec_cif.resolve()), hotspot_out_nums, items[i : i + chunk_size])
        for i in range(0, len(items), chunk_size)
    ]
    if cpu_workers < 1:
        raise ValueError("cpu_workers must be positive")
    if sorted(item[0] for item in items) != list(range(len(items))):
        raise ValueError("Candidate indices must cover the compact pool exactly once")
    audited = []
    if chunks:
        with ProcessPoolExecutor(max_workers=min(cpu_workers, len(chunks))) as pool:
            for res in pool.map(_audit_direct_cif_chunk, chunks):
                audited.extend(res)
    audited.sort(key=lambda x: x["row"]["cand_idx"])

    n_total = len(items)
    backbones = np.full((n_total, target_length, 4, 3), np.nan, dtype=np.float64)
    seen_seq: dict[str, int] = {}
    rows: list[dict[str, Any]] = []
    for item in audited:
        r = item["row"]
        idx = int(r["cand_idx"])
        if item["backbone"] is not None:
            backbones[idx] = item["backbone"]
        r["unique_sequence"] = False
        r["duplicate_of"] = None
        if r["valid"]:
            seq = r["sequence"]
            r["unique_sequence"] = seq not in seen_seq
            r["duplicate_of"] = seen_seq.get(seq)
            seen_seq.setdefault(seq, idx)
        r["C5"] = ""
        r["Cbeta8"] = ""
        rows.append(r)

    receptor = read_structure(rec_cif, ["A"], model=0)
    rec_xyz, _, rec_ids = receptor_arrays(receptor)
    epitope_ids = set(
        resolve_epitope(receptor, [{"chain": "A", "residue": int(n), "insertion_code": ""} for n in hotspot_out_nums])
    )
    valid_unique = [r["cand_idx"] for r in rows if r["valid"] and r["unique_sequence"]]
    c5_arr_all = np.full(n_total, np.nan, dtype=np.float64)
    cb8_arr_all = np.full(n_total, np.nan, dtype=np.float64)
    if valid_unique:
        c5_u, cb8_u = compute_c5_cbeta8(backbones[valid_unique], rec_xyz, rec_ids, epitope_ids)
        for idx, c5v, cb8v in zip(valid_unique, c5_u, cb8_u, strict=True):
            c5_arr_all[idx] = float(c5v)
            cb8_arr_all[idx] = float(cb8v)
            rows[idx]["C5"] = round(float(c5v), 6)
            rows[idx]["Cbeta8"] = round(float(cb8v), 6)

    n_070_viol = sum(r["audit_n_bb_rec_below_070"] + r["audit_n_bb_intra_below_070"] for r in rows if r["valid"])
    if n_070_viol != 0:
        raise AssertionError(f"{pdb}: Direct RFD4 accepted candidate had {n_070_viol} strict 0.70 violations!")

    out_dir.mkdir(parents=True, exist_ok=True)
    fields = [
        "pdb", "cand_idx", "generation_index", "source_wave", "valid", "reason", "sequence",
        "contains_cys", "readable_backbone", "unique_sequence", "duplicate_of",
        "receptor_fit_rmsd_A", "epitope_min_distance_A",
        "audit_n_bb_rec_below_070", "audit_n_bb_intra_below_070", "C5", "Cbeta8", "source_path",
    ]
    write_csv_atomic(out_dir / "all_candidates.csv.gz", rows, fields, gz=True)
    save_npz_atomic(
        out_dir / "pool_direct.npz",
        backbones=backbones,
        valid=np.asarray([r["valid"] for r in rows], dtype=bool),
        unique_sequence=np.asarray([r["unique_sequence"] for r in rows], dtype=bool),
        C5=c5_arr_all,
        Cbeta8=cb8_arr_all,
    )
    audit_rec = {
        "pdb": pdb,
        "target_length": int(target_length),
        "n_attempts": n_total,
        "n_valid": int(sum(r["valid"] for r in rows)),
        "n_unique_valid": len(valid_unique),
        "strict_070_failures": int(n_070_viol),
        "rejection_reasons": dict(Counter(r["reason"] for r in rows if not r["valid"])),
        "declared_epitope_residues": len(epitope_ids),
        "audit_wall_seconds": round(time.monotonic() - t0, 2),
        "compacted_disk_MiB": dir_size_mb(out_dir),
    }
    write_json_atomic(out_dir / "audit.json", audit_rec)
    return audit_rec


# ---------------------------------------------------------------------------
# Clustering & Matched Selection (exact V3 selection.py parity)
# ---------------------------------------------------------------------------

def greedy_cluster_indices(
    order: list[int],
    backbones: np.ndarray,
    radius: float = CLUSTER_RADIUS_A,
) -> tuple[list[int], list[np.ndarray]]:
    r2 = float(radius) ** 2
    centers: list[np.ndarray] = []
    labels: list[int] = []
    for idx in order:
        xyz = backbones[idx]
        cid = len(centers)
        for j, center in enumerate(centers):
            if float(np.mean(np.sum((xyz - center) ** 2, axis=-1))) < r2:
                cid = j
                break
        if cid == len(centers):
            centers.append(xyz)
        labels.append(cid)
    return labels, centers


def allocate_cluster_cap(
    order: list[int],
    backbones: np.ndarray,
    top_k: int,
    cap: int,
    *,
    radius: float = CLUSTER_RADIUS_A,
    backfill: bool = True,
) -> tuple[list[int], list[int], set[int], int]:
    if not order:
        return [], [], set(), 0
    r2 = float(radius) ** 2
    selected: list[int] = []
    centers: list[np.ndarray] = []
    counts: Counter[int] = Counter()
    alloc_labels: dict[int, int] = {}
    for idx in order:
        xyz = backbones[idx]
        cid = len(centers)
        for j, center in enumerate(centers):
            if float(np.mean(np.sum((xyz - center) ** 2, axis=-1))) < r2:
                cid = j
                break
        if cid == len(centers):
            centers.append(xyz)
        alloc_labels[idx] = cid
        if counts[cid] < cap:
            selected.append(idx)
            counts[cid] += 1
            if len(selected) == top_k:
                break
    added: list[int] = []
    if backfill and len(selected) < top_k:
        picked = set(selected)
        added = [idx for idx in order if idx not in picked][: top_k - len(selected)]
    final = selected + added
    final_labels, _ = greedy_cluster_indices(final, backbones, radius)
    if [alloc_labels[i] for i in final] != final_labels:
        raise AssertionError("cluster_cap label invariance violated")
    return final, final_labels, set(added), len(added)


def allocate_quota_80_20(
    order: list[int],
    backbones: np.ndarray,
    top_k: int = TOP_K,
    *,
    primary_fraction: float = 0.8,
    radius: float = CLUSTER_RADIUS_A,
    backfill: bool = True,
) -> tuple[list[int], list[int], set[int], int]:
    if not order:
        return [], [], set(), 0
    r2 = float(radius) ** 2
    primary = round(top_k * primary_fraction)
    selected: list[int] = []
    centers: list[np.ndarray] = []
    for rank, idx in enumerate(order):
        xyz = backbones[idx]
        cid = len(centers)
        for j, center in enumerate(centers):
            if float(np.mean(np.sum((xyz - center) ** 2, axis=-1))) < r2:
                cid = j
                break
        is_new = cid == len(centers)
        if is_new:
            centers.append(xyz)
        if rank < primary or is_new:
            selected.append(idx)
            if len(selected) == top_k:
                break
    added: list[int] = []
    if backfill and len(selected) < top_k:
        picked = set(selected)
        added = [idx for idx in order if idx not in picked][: top_k - len(selected)]
    final = selected + added
    final_labels, _ = greedy_cluster_indices(final, backbones, radius)
    return final, final_labels, set(added), len(added)


def select_matched_arms_for_target(
    selection_mode: str,
    *,
    direct_valid_unique: list[int],
    direct_order_epcov: list[int],
    direct_bb: np.ndarray,
    v3_order_sbb: list[int],
    v3_order_epcov: list[int],
    v3_bb: np.ndarray,
    top_k: int = TOP_K,
    min_cap: int = MIN_DYNAMIC_CAP,
    include_first100: bool = False,
) -> dict[str, Any]:
    """Compute exact matched (Stitch, Direct) selections for the requested E2 selection mode."""
    if selection_mode not in SELECTION_MODES:
        raise ValueError(f"Unknown selection_mode: {selection_mode!r}. Allowed: {sorted(SELECTION_MODES)}")

    d_l1_ep_lbl, _ = greedy_cluster_indices(direct_order_epcov, direct_bb, CLUSTER_RADIUS_A)
    v3_l1_ep_lbl, _ = greedy_cluster_indices(v3_order_epcov, v3_bb, CLUSTER_RADIUS_A)
    v3_l1_sbb_lbl, _ = greedy_cluster_indices(v3_order_sbb, v3_bb, CLUSTER_RADIUS_A)

    m_t_epcov_shared = resolve_dynamic_cluster_cap(
        {"direct_epcov": Counter(d_l1_ep_lbl), "v3_epcov": Counter(v3_l1_ep_lbl)},
        top_k=top_k,
        min_cap=min_cap,
    )
    m_t_sbb_shared = resolve_dynamic_cluster_cap(
        {"direct_epcov": Counter(d_l1_ep_lbl), "v3_sbb": Counter(v3_l1_sbb_lbl)},
        top_k=top_k,
        min_cap=min_cap,
    )

    spec = SELECTION_MODES[selection_mode]
    wanted_arms = [spec["stitch_arm"], spec["direct_arm"]]
    if include_first100 and "direct_first100" not in wanted_arms:
        wanted_arms.append("direct_first100")

    results: dict[str, dict[str, Any]] = {}
    for arm in wanted_arms:
        if arm == "direct_first100":
            sel = direct_valid_unique[: min(top_k, len(direct_valid_unique))]
            lbl, _ = greedy_cluster_indices(sel, direct_bb, CLUSTER_RADIUS_A)
            bf, cap_used, kind = set(), None, "direct"
        elif arm == "direct_epcov_global":
            sel = direct_order_epcov[: min(top_k, len(direct_order_epcov))]
            lbl, _ = greedy_cluster_indices(sel, direct_bb, CLUSTER_RADIUS_A)
            bf, cap_used, kind = set(), None, "direct"
        elif arm == "direct_epcov_cap":
            cap_val = m_t_sbb_shared if selection_mode in ("sbb_cap", "sbb_quota80") else m_t_epcov_shared
            sel, lbl, bf, _ = allocate_cluster_cap(direct_order_epcov, direct_bb, top_k, cap_val)
            cap_used, kind = cap_val, "direct"
        elif arm == "direct_epcov_cap10_self":
            sel, lbl, bf, _ = allocate_cluster_cap(direct_order_epcov, direct_bb, top_k, min_cap)
            cap_used, kind = min_cap, "direct"
        elif arm == "v3_sbb_global":
            sel = v3_order_sbb[: min(top_k, len(v3_order_sbb))]
            lbl, _ = greedy_cluster_indices(sel, v3_bb, CLUSTER_RADIUS_A)
            bf, cap_used, kind = set(), None, "stitch"
        elif arm == "v3_epcov_global":
            sel = v3_order_epcov[: min(top_k, len(v3_order_epcov))]
            lbl, _ = greedy_cluster_indices(sel, v3_bb, CLUSTER_RADIUS_A)
            bf, cap_used, kind = set(), None, "stitch"
        elif arm == "v3_epcov_cap":
            sel, lbl, bf, _ = allocate_cluster_cap(v3_order_epcov, v3_bb, top_k, m_t_epcov_shared)
            cap_used, kind = m_t_epcov_shared, "stitch"
        elif arm == "v3_sbb_cap":
            sel, lbl, bf, _ = allocate_cluster_cap(v3_order_sbb, v3_bb, top_k, m_t_sbb_shared)
            cap_used, kind = m_t_sbb_shared, "stitch"
        elif arm == "v3_sbb_cap10_self":
            sel, lbl, bf, _ = allocate_cluster_cap(v3_order_sbb, v3_bb, top_k, min_cap)
            cap_used, kind = min_cap, "stitch"
        elif arm == "v3_epcov_cap10_self":
            sel, lbl, bf, _ = allocate_cluster_cap(v3_order_epcov, v3_bb, top_k, min_cap)
            cap_used, kind = min_cap, "stitch"
        elif arm == "v3_sbb_quota80":
            sel, lbl, bf, _ = allocate_quota_80_20(v3_order_sbb, v3_bb, top_k)
            cap_used, kind = None, "stitch"
        else:
            raise ValueError(f"Unsupported arm: {arm}")
        results[arm] = {
            "source_kind": kind,
            "selected_indices": sel,
            "cluster_labels": lbl,
            "backfilled_set": bf,
            "cap_used": cap_used,
            "n_clusters_2p5A": len(set(lbl)),
        }

    return {
        "selection_mode": selection_mode,
        "stitch_arm": spec["stitch_arm"],
        "direct_arm": spec["direct_arm"],
        "direct_l1_clusters_2p5A": len(set(d_l1_ep_lbl)),
        "v3_l1_clusters_2p5A_sbb": len(set(v3_l1_sbb_lbl)),
        "v3_l1_clusters_2p5A_epcov": len(set(v3_l1_ep_lbl)),
        "m_t_epcov_shared": int(m_t_epcov_shared),
        "m_t_sbb_shared": int(m_t_sbb_shared),
        "arms": results,
    }


# ---------------------------------------------------------------------------
# Dpep AF3 Receptor Preparation, Cache Verification & Persistent 8-GPU AF3
# ---------------------------------------------------------------------------

def prepare_dpep_receptor_entry(
    pdb: str,
    ref_receptor_seq: str,
    target_json_dir: Path,
    *,
    materialize: bool = True,
) -> dict[str, Any]:
    """Verify Dpep AF3 receptor MSA JSON alignment and optionally write stripped receptor JSON."""
    src = DPEP_AF3_ROOT / pdb / f"{pdb}_data.json"
    if not src.is_file():
        raise FileNotFoundError(f"Missing Dpep AF3 JSON for {pdb}: {src}")
    raw = v3_af3.expanded_input(src)
    prots = [s["protein"] for s in raw["sequences"] if "protein" in s]
    rec_prot = dict(max(prots, key=lambda x: len(x["sequence"])))
    rec_prot["id"] = "A"
    dpep_seq = rec_prot["sequence"]

    aln = gemmi.align_string_sequences(list(dpep_seq), list(ref_receptor_seq), [])
    g1, g2 = aln.add_gaps(dpep_seq, 1), aln.add_gaps(ref_receptor_seq, 2)
    i = j = 0
    pairs: list[list[int]] = []
    for c1, c2 in zip(g1, g2, strict=True):
        if c1 != "-" and c2 != "-":
            if c1 == c2:
                pairs.append([i, j])
            i += 1
            j += 1
        elif c1 != "-":
            i += 1
        elif c2 != "-":
            j += 1
    if len(pairs) < len(ref_receptor_seq) - 2:
        raise RuntimeError(f"{pdb}: ref receptor ({len(ref_receptor_seq)}) matched only {len(pairs)} in Dpep")

    target_path = target_json_dir / f"{pdb}_target_data.json"
    if target_path.is_file():
        cached = v3_af3.expanded_input(target_path)
        v3_af3._validate_receptor(cached)
        if cached["sequences"][0]["protein"] != rec_prot:
            raise ValueError(f"Cached receptor differs from its source: {target_path}")
    elif materialize:
        payload = {
            "name": f"{pdb}_target",
            "dialect": raw.get("dialect", "alphafold3"),
            "version": raw.get("version", 1),
            "modelSeeds": list(v3_af3.AF3_SEEDS),
            "sequences": [{"protein": rec_prot}],
        }
        v3_af3._validate_receptor(payload)
        write_json_atomic(target_path, payload)

    return {
        "pdb": pdb,
        "source_dpep_json": str(src.resolve()),
        "target_json": str(target_path.resolve()),
        "dpep_receptor_sequence": dpep_seq,
        "dpep_receptor_length": len(dpep_seq),
        "ref_receptor_length": len(ref_receptor_seq),
        "matched_residue_pairs": pairs,
        "has_unpaired_msa": bool(rec_prot.get("unpairedMsa")),
        "template_count": len(rec_prot.get("templates") or ()),
    }


def _provenance_candidates(
    pred_dir: Path,
    pdb: str,
    seq: str,
    own_cache: Path | None,
    own_work: Path | None,
    readonly_roots: tuple[Path, ...],
) -> list[Path]:
    tag = "lin_" + seq.lower()
    resolved = pred_dir.resolve()
    cands: list[Path] = []
    inline = resolved / "input.json"
    if inline.is_file():
        cands.append(inline)
    if own_cache is not None and own_work is not None and resolved == (own_cache.resolve() / pdb / tag):
        durable = paths.prepared_inputs(own_cache, own_work) / pdb / f"{tag}.json"
        if durable.is_file():
            cands.append(durable)
        else:
            cands.extend(sorted((own_work / "inputs").glob(f"{pdb}_s*_gpu*/{tag}.json")))
    for root in readonly_roots:
        if not root.exists():
            continue
        if resolved == (root.resolve() / pdb / tag):
            work_name = "_work_af3_pool" if root.name == "af3_pool" else "_work_af3"
            cached_work = root.parent if root.parent.parent == paths.AF3 else root.parent / work_name
            durable = cached_work / "prepared_inputs" / pdb / f"{tag}.json"
            if durable.is_file():
                cands.append(durable)
            else:
                cands.extend(sorted((cached_work / "inputs").glob(f"{pdb}_s*_gpu*/{tag}.json")))
            break
    seen: set[Path] = set()
    uniq: list[Path] = []
    for p in cands:
        rp = p.resolve()
        if rp not in seen:
            seen.add(rp)
            uniq.append(p)
    return uniq


_WORKER_RECEPTOR_CACHE: dict[str, dict[str, Any]] = {}


def _load_receptor_template_for_verify(target_json_str: str, source_dpep_str: str) -> dict[str, Any]:
    key = target_json_str if paths.stored_path(target_json_str).is_file() else source_dpep_str
    template = _WORKER_RECEPTOR_CACHE.get(key)
    if template is not None:
        return template
    if paths.stored_path(target_json_str).is_file():
        template = v3_af3.expanded_input(paths.stored_path(target_json_str))
        template["sequences"][0]["protein"]["id"] = "A"
    else:
        raw = v3_af3.expanded_input(Path(source_dpep_str))
        prots = [s["protein"] for s in raw["sequences"] if "protein" in s]
        rec_prot = dict(max(prots, key=lambda x: len(x["sequence"])))
        rec_prot["id"] = "A"
        template = {
            "name": f"{Path(source_dpep_str).parent.name}_target",
            "dialect": raw.get("dialect", "alphafold3"),
            "version": raw.get("version", 1),
            "modelSeeds": list(v3_af3.AF3_SEEDS),
            "sequences": [{"protein": rec_prot}],
        }
    _WORKER_RECEPTOR_CACHE[key] = template
    return template


def _worker_verify_af3_chunk(
    args: tuple[str, str, str, list[str], str | None, str | None, list[str]],
) -> list[dict[str, Any]]:
    pdb, target_json_str, source_dpep_str, seqs, own_cache_str, own_work_str, ro_strs = args
    own_cache = Path(own_cache_str) if own_cache_str else None
    own_work = Path(own_work_str) if own_work_str else None
    readonly_roots = tuple(Path(p) for p in ro_strs)

    search_roots: list[tuple[str, Path]] = []
    if own_cache is not None and own_cache.exists():
        search_roots.append(("owned_af3_cache", own_cache))
    for root in readonly_roots:
        if root.exists():
            try:
                label = str(root.relative_to(REPO))
            except ValueError:
                label = str(root)
            search_roots.append((label, root))

    out = []
    for seq in seqs:
        tag = "lin_" + seq.lower()
        hit = None
        checked: set[Path] = set()
        for label, root in search_roots:
            cand = root / pdb / tag
            if not cand.is_dir():
                continue
            resolved = cand.resolve()
            if resolved in checked:
                continue
            checked.add(resolved)
            prov = _provenance_candidates(cand, pdb, seq, own_cache, own_work, readonly_roots)
            if not prov:
                continue
            try:
                template = _load_receptor_template_for_verify(target_json_str, source_dpep_str)
                models = v3_af3._verify(resolved, prov, template, seq)
                hit = {
                    "pdb": pdb,
                    "sequence": seq,
                    "status": "cached",
                    "prediction_dir": str(resolved),
                    "cache_root": label,
                    "sample_count": len(models),
                }
                break
            except Exception:
                continue
        if hit is not None:
            out.append(hit)
        else:
            out.append({
                "pdb": pdb,
                "sequence": seq,
                "status": "missing",
                "prediction_dir": None,
                "cache_root": None,
                "sample_count": 0,
            })
    return out


def verify_af3_cache_parallel(
    union_seqs_by_pdb: dict[str, set[str]],
    dpep_manifest: dict[str, dict[str, Any]],
    own_cache_root: Path,
    own_work_dir: Path,
    *,
    cpu_workers: int = 16,
    extra_readonly_roots: tuple[Path, ...] = (),
) -> tuple[dict[str, dict[str, dict[str, Any]]], dict[str, list[str]], Counter[str]]:
    ro_roots = tuple(dict.fromkeys((*extra_readonly_roots, *READONLY_AF3_CACHE_ROOTS)))
    ro_strs = [str(p) for p in ro_roots]
    chunks = []
    for pdb in sorted(union_seqs_by_pdb):
        seqs = sorted(union_seqs_by_pdb[pdb])
        tjson = dpep_manifest[pdb]["target_json"]
        sjson = dpep_manifest[pdb]["source_dpep_json"]
        for start in range(0, len(seqs), 20):
            chunks.append((pdb, tjson, sjson, seqs[start : start + 20], str(own_cache_root), str(own_work_dir), ro_strs))

    cache_index: dict[str, dict[str, dict[str, Any]]] = {p: {} for p in union_seqs_by_pdb}
    pending_by_pdb: dict[str, list[str]] = {p: [] for p in union_seqs_by_pdb}
    hits_by_root: Counter[str] = Counter()
    if chunks:
        with ProcessPoolExecutor(max_workers=min(cpu_workers, len(chunks))) as pool:
            for chunk_res in pool.map(_worker_verify_af3_chunk, chunks):
                for rec in chunk_res:
                    pdb, seq = rec["pdb"], rec["sequence"]
                    cache_index[pdb][seq] = rec
                    if rec["status"] == "cached":
                        hits_by_root[rec["cache_root"]] += 1
                    else:
                        pending_by_pdb[pdb].append(seq)
    return cache_index, pending_by_pdb, hits_by_root


def load_af3_machine_config(jax_cache_dir: Path) -> dict[str, Any]:
    raw = json.loads(MACHINE_JSON.read_text(encoding="utf-8"))
    af3_py = Path(AF3_PYTHON)
    if not af3_py.exists():
        af3_py = Path(raw["af3_python"])
    machine = {
        "af3_python": str(af3_py),
        "af3_root": str(Path(raw["af3_root"]).resolve()),
        "model_dir": str(Path(raw["model_dir"]).resolve()),
        "jax_cache_dir": str(jax_cache_dir.resolve()),
        "cpu_threads": 1,
        "min_bucket": 128,
    }
    for key in ("af3_python", "af3_root", "model_dir"):
        if not Path(machine[key]).exists():
            raise FileNotFoundError(f"Configured AF3 {key} does not exist: {machine[key]}")
    return machine


def build_af3_shard_plan(
    pending_by_pdb: dict[str, list[str]],
    dpep_manifest: dict[str, dict[str, Any]],
    gpus: list[int],
    *,
    min_bucket: int = 128,
) -> tuple[list[dict[str, Any]], dict[int, int]]:
    total = sum(len(v) for v in pending_by_pdb.values())
    if total == 0:
        return [], {g: 0 for g in gpus}
    if not gpus or len(gpus) != len(set(gpus)):
        raise ValueError("Nonempty work requires distinct GPU IDs")
    shard_size = min(8, max(1, (total + len(gpus) - 1) // len(gpus)))
    plan = []
    for pdb, seqs in sorted(pending_by_pdb.items()):
        if not seqs:
            continue
        ordered = sorted(set(seqs), key=lambda x: (len(x), x))
        rec_len = int(dpep_manifest[pdb]["dpep_receptor_length"])
        for shard_idx, start in enumerate(range(0, len(ordered), shard_size)):
            chunk = ordered[start : start + shard_size]
            bucket = max(min_bucket, rec_len + max(len(s) for s in chunk))
            cost = len(chunk) * (bucket ** 2)
            plan.append({
                "pdb": pdb,
                "shard": shard_idx,
                "sequences": chunk,
                "count": len(chunk),
                "bucket": bucket,
                "token_squared_cost": cost,
            })
    plan.sort(key=lambda item: (-item["token_squared_cost"], item["pdb"], item["shard"]))
    loads = {g: 0 for g in gpus}
    for item in plan:
        gpu = min(loads, key=lambda g: (loads[g], g))
        item["estimated_gpu"] = gpu
        loads[gpu] += item["token_squared_cost"]
    return plan, loads


def assert_writable_isolated(owned_paths: list[Path], extra_readonly: tuple[Path, ...] = ()) -> None:
    resolved_ro = [r.resolve() for r in (*extra_readonly, *READONLY_AF3_CACHE_ROOTS) if r.exists()]
    for path in owned_paths:
        rp = path.resolve()
        for ro in resolved_ro:
            if rp.is_relative_to(ro) or ro.is_relative_to(rp):
                raise ValueError(f"Writable path overlaps read-only cache: {path} vs {ro}")


def run_missing_af3_persistent(
    af3_cache: Path,
    work_dir: Path,
    pending_by_pdb: dict[str, list[str]],
    dpep_manifest: dict[str, dict[str, Any]],
    gpus: list[int],
) -> dict[str, Any]:
    if not any(pending_by_pdb.values()):
        return {"status": "no_missing_pairs", "dispatched_pairs": 0, "wall_seconds": 0.0, "shards": []}
    jax_cache = work_dir / "jax_cache"
    assert_writable_isolated([af3_cache, work_dir, jax_cache])
    af3_cache.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)
    machine = load_af3_machine_config(jax_cache)
    shard_plan, est_loads = build_af3_shard_plan(pending_by_pdb, dpep_manifest, gpus, min_bucket=machine["min_bucket"])
    if not shard_plan:
        return {"status": "no_missing_pairs", "dispatched_pairs": 0, "wall_seconds": 0.0, "shards": []}

    worker_templates: dict[str, dict[str, Any]] = {}
    for pdb, seqs in sorted(pending_by_pdb.items()):
        if not seqs:
            continue
        template = v3_af3.expanded_input(paths.stored_path(dpep_manifest[pdb]["target_json"]))
        v3_af3._validate_receptor(template)
        template["sequences"][0]["protein"]["id"] = "A"
        rec_dir = work_dir / "receptors" / pdb
        rec_dir.mkdir(parents=True, exist_ok=True)
        w_tmpl = v3_af3._worker_template(template, rec_dir)
        worker_templates[pdb] = w_tmpl
        for seq in sorted(set(seqs)):
            tag = "lin_" + seq.lower()
            dst = af3_cache / pdb / tag
            if dst.exists():
                prev = work_dir / "incomplete" / pdb / f"{tag}_{time.time_ns()}"
                prev.parent.mkdir(parents=True, exist_ok=True)
                dst.rename(prev)
            prep_path = paths.prepared_inputs(af3_cache, work_dir) / pdb / f"{tag}.json"
            v3_af3.write_json(prep_path, v3_af3.expected_input(w_tmpl, seq))

    jobs = [
        (item["pdb"], item["shard"], item["sequences"], worker_templates[item["pdb"]], af3_cache / item["pdb"])
        for item in shard_plan
    ]
    t0 = time.monotonic()
    shard_results = v3_af3._run_persistent_shards(
        jobs,
        gpus,
        work_dir,
        machine["cpu_threads"],
        machine=machine,
        min_bucket=machine["min_bucket"],
        record_tag=True,
    )
    return {
        "status": "completed",
        "gpus": gpus,
        "dispatched_pairs": sum(item["count"] for item in shard_plan),
        "estimated_gpu_loads": est_loads,
        "workers_started": machine.get("workers_started", 0),
        "wall_seconds": round(time.monotonic() - t0, 2),
        "shards": shard_results,
    }


# ---------------------------------------------------------------------------
# Parallel 15-Model AF3 Parsing & Unified-Frame Metrics / Partitions / Stats
# ---------------------------------------------------------------------------

_PARSE_REF_CACHE: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}


def _worker_parse_af3_chunk(
    payload: tuple[str, str, list[list[int]], list[tuple[str, str]]],
) -> list[dict[str, Any]]:
    pdb, rec_cif_str, matched_pairs, items = payload
    cached = _PARSE_REF_CACHE.get(rec_cif_str)
    if cached is None:
        receptor = read_structure(Path(rec_cif_str), ["A"], model=0)
        cached = _reference(receptor)
        _PARSE_REF_CACHE[rec_cif_str] = cached
    ref_bb, _, _ = cached
    pairs = [(int(a), int(b)) for a, b in matched_pairs]

    out = []
    for seq, pred_dir_str in items:
        pred_dir = Path(pred_dir_str)
        models = []
        for seed, sample in v3_af3.MODEL_GRID:
            sample_dir = pred_dir / f"seed-{seed}_sample-{sample}"
            cif_path, summary_path = v3_af3._sample_files(sample_dir)
            _, _, plddt = v3_af3.read_model_sample(cif_path, seq)
            conf = v3_af3.confidence(json.loads(v3_af3.read_text(summary_path)))
            models.append({
                "seed": seed,
                "sample": sample,
                "structure": str(cif_path.resolve()),
                "summary": str(summary_path.resolve()),
                "peptide_plddt": float(plddt),
                **conf,
            })
        primary = select_primary(models, grid=v3_af3.MODEL_GRID)
        rec_bb_pred, pep_bb_pred = _model_backbones(primary["structure"], seq)
        aligned_pep = _align_to_reference(rec_bb_pred, pep_bb_pred, ref_bb, pairs)
        out.append({
            "pdb": pdb,
            "sequence": seq,
            "prediction_dir": str(pred_dir.resolve()),
            "primary": primary,
            "aligned_pep_bb": aligned_pep,
        })
    return out


def parse_af3_predictions_parallel(
    targets: list[str],
    cache_index: dict[str, dict[str, dict[str, Any]]],
    rec_cif_by_pdb: dict[str, Path],
    dpep_manifest: dict[str, dict[str, Any]],
    *,
    cpu_workers: int = 16,
) -> dict[tuple[str, str], dict[str, Any]]:
    chunks = []
    for pdb in targets:
        avail = [
            (seq, rec["prediction_dir"])
            for seq, rec in sorted(cache_index[pdb].items())
            if rec["status"] == "cached"
        ]
        pairs = dpep_manifest[pdb]["matched_residue_pairs"]
        rec_str = str(rec_cif_by_pdb[pdb].resolve())
        for start in range(0, len(avail), 12):
            chunks.append((pdb, rec_str, pairs, avail[start : start + 12]))
    parsed: dict[tuple[str, str], dict[str, Any]] = {}
    if chunks:
        with ProcessPoolExecutor(max_workers=min(cpu_workers, len(chunks))) as pool:
            for chunk_res in pool.map(_worker_parse_af3_chunk, chunks):
                for rec in chunk_res:
                    parsed[(rec["pdb"], rec["sequence"])] = rec
    return parsed


def greedy_cluster_arrays(bb_list: list[np.ndarray], radius: float) -> tuple[list[int], list[np.ndarray]]:
    r2 = float(radius) ** 2
    centers: list[np.ndarray] = []
    labels: list[int] = []
    for xyz in bb_list:
        cid = len(centers)
        for j, center in enumerate(centers):
            if xyz.shape == center.shape and float(np.mean(np.sum((xyz - center) ** 2, axis=-1))) < r2:
                cid = j
                break
        if cid == len(centers):
            centers.append(xyz)
        labels.append(cid)
    return labels, centers


def _min_rmsd(ref_bb: np.ndarray, pool_bb: np.ndarray) -> float:
    if len(pool_bb) == 0:
        return float("inf")
    d2 = np.mean(np.sum((pool_bb - ref_bb[None, ...]) ** 2, axis=-1), axis=(-1, -2))
    return float(np.sqrt(np.min(d2)))


def partition_union_hits(
    stitch_hit_bb: list[np.ndarray],
    direct_hit_bb: list[np.ndarray],
    *,
    radius: float = CLUSTER_RADIUS_A,
) -> dict[str, Any]:
    """Unified receptor-frame Shared / Stitch-Only / Direct-Only AF3 hit-cluster partition."""
    n_st, n_di = len(stitch_hit_bb), len(direct_hit_bb)
    lbl_sf, _ = greedy_cluster_arrays(stitch_hit_bb + direct_hit_bb, radius)
    st_sf, di_sf = set(lbl_sf[:n_st]), set(lbl_sf[n_st:])
    union_sf = {
        "total": len(st_sf | di_sf),
        "shared": len(st_sf & di_sf),
        "stitch_only": len(st_sf - di_sf),
        "direct_only": len(di_sf - st_sf),
    }
    lbl_df, _ = greedy_cluster_arrays(direct_hit_bb + stitch_hit_bb, radius)
    di_df, st_df = set(lbl_df[:n_di]), set(lbl_df[n_di:])
    union_df = {
        "total": len(st_df | di_df),
        "shared": len(st_df & di_df),
        "stitch_only": len(st_df - di_df),
        "direct_only": len(di_df - st_df),
    }
    _, st_reps = greedy_cluster_arrays(stitch_hit_bb, radius)
    _, di_reps = greedy_cluster_arrays(direct_hit_bb, radius)
    st_arr = np.stack(stitch_hit_bb) if stitch_hit_bb else np.empty((0, 0, 4, 3))
    di_arr = np.stack(direct_hit_bb) if direct_hit_bb else np.empty((0, 0, 4, 3))
    st_match = sum(_min_rmsd(r, di_arr) < radius for r in st_reps)
    di_match = sum(_min_rmsd(r, st_arr) < radius for r in di_reps)
    return {
        "radius_A": float(radius),
        "stitch_hit_clusters": len(st_reps),
        "direct_hit_clusters": len(di_reps),
        "union_stitch_first": union_sf,
        "union_direct_first": union_df,
        "stitch_reps_matched_to_direct_hits": int(st_match),
        "stitch_reps_only": int(len(st_reps) - st_match),
        "direct_reps_matched_to_stitch_hits": int(di_match),
        "direct_reps_only": int(len(di_reps) - di_match),
    }


def sign_flip_pvalue(delta: list[float]) -> float:
    vals = np.asarray([x for x in delta if abs(x) > 1e-12], dtype=float)
    n = len(vals)
    if n == 0:
        return 1.0
    observed = abs(float(vals.sum()))
    if n <= 20:
        extreme = 0
        total = 1 << n
        for start in range(0, total, 65536):
            ints = np.arange(start, min(start + 65536, total), dtype=np.uint64)
            signs = ((ints[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(float) * 2.0 - 1.0
            extreme += int(np.count_nonzero(np.abs(signs @ vals) >= observed - 1e-12))
        return float(extreme / total)
    rng = np.random.default_rng(42)
    signs = rng.choice([-1.0, 1.0], size=(100000, n))
    return float((np.count_nonzero(np.abs(signs @ vals) >= observed - 1e-12) + 1) / 100001)


def paired_bootstrap_ci(delta: list[float], draws: int = 10000, seed: int = 42) -> tuple[float, float]:
    vals = np.asarray(delta, dtype=float)
    if len(vals) == 0:
        return float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(vals), size=(draws, len(vals)))
    means = vals[idx].mean(axis=1)
    lo, hi = np.quantile(means, [0.025, 0.975])
    return float(lo), float(hi)


def evaluate_selected_entries(
    entries: list[dict[str, Any]],
    parsed_af3: dict[tuple[str, str], dict[str, Any]],
    rec_cif_by_pdb: dict[str, Path],
    hotspot_out_nums_by_pdb: dict[str, list[int]],
    arms: list[str],
    targets: list[str],
    *,
    top_k: int = TOP_K,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[tuple[str, str], list[np.ndarray]]]:
    """Score every selected entry in unified receptor frame with Hit@K, High@K, and 2.5A + 2.0A clusters."""
    bb_cache: dict[str, np.ndarray] = {}

    def get_bb(path_str: str, cand_idx: int) -> np.ndarray:
        arr = bb_cache.get(path_str)
        if arr is None:
            with np.load(paths.stored_path(path_str), allow_pickle=False) as arc:
                arr = np.asarray(arc["backbones"], dtype=np.float64)
            bb_cache[path_str] = arr
        return arr[cand_idx]

    by_pdb_arm: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for e in entries:
        by_pdb_arm[(e["pdb"], e["arm"])].append(e)

    all_metric_rows: list[dict[str, Any]] = []
    per_target_arm_rows: list[dict[str, Any]] = []
    hit_bb_by_pdb_arm: dict[tuple[str, str], list[np.ndarray]] = {}

    for pdb in targets:
        receptor = read_structure(rec_cif_by_pdb[pdb], ["A"], model=0)
        _, rec_xyz, rec_ids = _reference(receptor)
        epi_ids = set(
            resolve_epitope(
                receptor,
                [{"chain": "A", "residue": int(n), "insertion_code": ""} for n in hotspot_out_nums_by_pdb[pdb]],
            )
        )
        for arm in arms:
            arm_entries = sorted(by_pdb_arm[(pdb, arm)], key=lambda r: int(r["rank"]))
            eval_rows = []
            hit_rows: list[tuple[int, np.ndarray]] = []
            n_incomplete = 0
            for e in arm_entries:
                pred = parsed_af3.get((pdb, e["sequence"]))
                if pred is None:
                    n_incomplete += 1
                    continue
                des_bb = get_bb(e["backbones_path"], int(e["cand_idx"]))
                aligned_pep = pred["aligned_pep_bb"]
                primary = pred["primary"]
                geom = decompose_pose_geometry(
                    des_bb,
                    aligned_pep,
                    rec_heavy_xyz=rec_xyz,
                    rec_heavy_res_ids=rec_ids,
                    declared_epitope_res_ids=epi_ids,
                    contact_cutoff_A=5.0,
                )
                rmsd = float(geom["recomputed_bb_rmsd_A"])
                outcome = classify_outcome(
                    full_070=bool(e["full_070"]),
                    plddt=float(primary["peptide_plddt"]),
                    iptm=float(primary["iptm"]),
                    bb_rmsd_A=rmsd,
                )
                is_hit = outcome == "hit"
                is_high = bool(is_hit and primary["peptide_plddt"] > 85.0 and primary["iptm"] > 0.85)
                mech = (
                    classify_wrong_pose_mechanism(
                        self_bb_rmsd_A=geom["self_bb_rmsd_A"],
                        nc_axis_cos=geom["nc_axis_cos"],
                        bb_contact_jaccard=geom["bb_contact_jaccard"],
                        pred_on_declared_epitope_frac=geom["pred_on_declared_epitope_frac"],
                    )
                    if outcome == "wrong_pose"
                    else ""
                )
                seq_feats = compute_sequence_features(e["sequence"], e.get("owners"))
                r_idx = len(eval_rows)
                if is_hit:
                    hit_rows.append((r_idx, des_bb))
                eval_rows.append({
                    "entry_id": e["entry_id"],
                    "arm": arm,
                    "pdb": pdb,
                    "target_length": int(e["target_length"]),
                    "rank": int(e["rank"]),
                    "cand_idx": int(e["cand_idx"]),
                    "sequence": e["sequence"],
                    "full_070": bool(e["full_070"]),
                    "C5": float(e["C5"]),
                    "Cbeta8": float(e["Cbeta8"]),
                    "sbb_soft_score": e.get("sbb_soft_score"),
                    "seed": int(primary["seed"]),
                    "sample": int(primary["sample"]),
                    "peptide_plddt": float(primary["peptide_plddt"]),
                    "iptm": float(primary["iptm"]),
                    "min_pae": float(primary["min_pae"]),
                    "ipae": float(primary["ipae"]),
                    "ranking_score": float(primary["ranking_score"]),
                    "peptide_backbone_rmsd_A": rmsd,
                    "self_bb_rmsd_A": float(geom["self_bb_rmsd_A"]),
                    "com_shift_A": float(geom["com_shift_A"]),
                    "nc_axis_cos": geom["nc_axis_cos"],
                    "bb_contact_jaccard": float(geom["bb_contact_jaccard"]),
                    "pred_on_declared_epitope_frac": geom["pred_on_declared_epitope_frac"],
                    "hit": is_hit,
                    "high": is_high,
                    "outcome": outcome,
                    "wrong_pose_mechanism": mech,
                    "hit_cluster_2p5A": None,
                    "hit_cluster_2p0A": None,
                    **seq_feats,
                })

            hit_bbs = [bb for _, bb in hit_rows]
            lbl_25, _ = greedy_cluster_arrays(hit_bbs, CLUSTER_RADIUS_A)
            lbl_20, _ = greedy_cluster_arrays(hit_bbs, SENSITIVITY_CLUSTER_RADIUS_A)
            for (r_idx, _), c25, c20 in zip(hit_rows, lbl_25, lbl_20, strict=True):
                eval_rows[r_idx]["hit_cluster_2p5A"] = int(c25)
                eval_rows[r_idx]["hit_cluster_2p0A"] = int(c20)
            hit_bb_by_pdb_arm[(pdb, arm)] = hit_bbs
            all_metric_rows.extend(eval_rows)

            counts = Counter(r["outcome"] for r in eval_rows)
            hits, wrong = counts["hit"], counts["wrong_pose"]
            highs = sum(1 for r in eval_rows if r["high"])
            t_len = int(arm_entries[0]["target_length"]) if arm_entries else 0
            per_target_arm_rows.append({
                "pdb": pdb,
                "arm": arm,
                "target_length": t_len,
                "requested_slots": top_k,
                "selected_slots": len(arm_entries),
                "complete_entries": len(eval_rows),
                "incomplete_entries": n_incomplete,
                "hit_count": hits,
                "high_count": highs,
                "hit_at_k": float(hits / top_k),
                "high_at_k": float(highs / top_k),
                "hit_clusters_2p5A": len(set(lbl_25)),
                "hit_clusters_2p0A": len(set(lbl_20)),
                "conf_pass_count": hits + wrong,
                "conf_pass_wrong_pose_count": wrong,
                "mean_C5_selected": float(np.mean([e["C5"] for e in arm_entries])) if arm_entries else 0.0,
                **{f"n_{k}": counts[k] for k in OUTCOMES},
            })

    return all_metric_rows, per_target_arm_rows, hit_bb_by_pdb_arm


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="CPU-only utility self-check")
    parser.add_argument("--dry-run", action="store_true", required=True)
    parser.parse_args()
    set_cpu_only_env()
    empty = np.empty((0, 8, 4, 3))
    selected = select_matched_arms_for_target(
        "sbb_cap10_self", direct_valid_unique=[], direct_order_epcov=[], direct_bb=empty,
        v3_order_sbb=[], v3_order_epcov=[], v3_bb=empty,
    )
    assert all(not a["selected_indices"] for a in selected["arms"].values())
    assert build_af3_shard_plan({}, {}, [0, 1]) == ([], {0: 0, 1: 0})
    assert paired_bootstrap_ci([0.0] * 12) == (0.0, 0.0)
    print(json.dumps({"status": "PASS", "gpu_used": False, "checks": 3}))
