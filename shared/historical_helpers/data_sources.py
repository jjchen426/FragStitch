"""Read the existing E0 pools and AF3 protocol without modifying their files."""
from __future__ import annotations

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import experiment_paths as paths

import csv
import gzip
import json
import os

os.environ["CUDA_VISIBLE_DEVICES"] = ""
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_name] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

RUN_ROOT = paths.RANK
REPO = paths.REPO
E0_ROOT = paths.EQUAL
E10_ROOT = paths.SCALING
BASELINE_ROOT = paths.BUDGET_AUDIT
for _path in (paths.ENGINE / 'src',
              paths.CODE,):
    sys.path.insert(0, str(_path))

import numpy as np
import step1_audit_and_select as e0
import audit_plan03_e0_e10_baseline as baseline
from fragment_stitch_v3.prepare.structures import receptor_arrays

TARGETS = tuple(e0.ALL_23_ORDERED)
ARMS = {"v3": "v3_sbb_cap10_self", "direct": "direct_epcov_cap10_self"}
CACHE_ROOTS = tuple(dict.fromkeys((paths.prediction_cache(paths.EQUAL), paths.prediction_cache(paths.SCALING),
                                 *e0.READONLY_AF3_CACHE_ROOTS,
                                 *baseline.pu.READONLY_AF3_CACHE_ROOTS)))


def read_json(path):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as stream:
        return json.load(stream)


def read_csv(path):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    temporary.replace(path)


def write_csv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def receptor_context(pdb):
    root = e0.S1_SEARCH_ROOT if pdb in e0.STAGE1_TARGETS else e0.S2_SEARCH_ROOT
    settings = read_json(root / pdb / "settings.json")
    receptor = read_json(paths.stored_path(settings["neutral_receptor"]))["receptor"]
    xyz, radii, ids = receptor_arrays(receptor)
    chains = {}
    for residue in receptor["residues"]:
        chains.setdefault(residue["chain"], []).append(e0.AA3_TO_AA1[residue["name"]])
    return dict(pdb=pdb, settings=settings, receptor=receptor, xyz=xyz, radii=radii,
                residue_ids=ids, epitope_ids=set(e0.resolve_epitope(receptor, settings["epitope_hotspots"])),
                sequences={chain: "".join(seq) for chain, seq in chains.items()})


def load_pools(pdb, context):
    """Return all legal unique E0 candidates, with original candidate IDs intact."""
    v = e0.load_v3_frozen_pool(pdb, context["xyz"], context["residue_ids"], context["epitope_ids"])
    vid = v["indices_disc"]
    vi = {idx: row for row, idx in enumerate(vid)}
    pools = {"v3": dict(
        cand_idx=np.array(vid, dtype=np.int64), backbones=v["backbones"][vid],
        sequences=np.array([v["rep_seq_by_idx"][i] for i in vid], dtype=str),
        old_score=np.array([v["sbb_soft_map"][i] for i in vid]),
        old_order=np.array([vi[i] for i in v["order_sbb"]], dtype=np.int64),
        backbones_path=v["backbones_path"], raw_count=v["n_logical_records"],
        unique_count=len(vid), strict_070_failures=0,
    )}
    directory = E0_ROOT / "direct_100h" / pdb
    records = read_csv(directory / "all_candidates.csv.gz")
    valid = [r for r in records if r["valid"] == "True" and r["unique_sequence"] == "True"]
    indices = [int(r["cand_idx"]) for r in valid]
    assert len(set(r["sequence"] for r in valid)) == len(valid)
    assert all(int(r["audit_n_bb_rec_below_070"]) == 0 and
               int(r["audit_n_bb_intra_below_070"]) == 0 for r in valid)
    with np.load(directory / "backbones.npz", allow_pickle=False) as archive:
        bb = np.asarray(archive["backbones"], dtype=np.float64)
    assert len(bb) == len(records)
    scores = np.array([float(r["C5"]) for r in valid])
    pools["direct"] = dict(
        cand_idx=np.array(indices, dtype=np.int64), backbones=bb[indices],
        sequences=np.array([r["sequence"] for r in valid], dtype=str), old_score=scores,
        old_order=np.array(sorted(range(len(valid)), key=lambda i: (-scores[i], indices[i])), dtype=np.int64),
        backbones_path=str(directory / "backbones.npz"), raw_count=len(records),
        unique_count=len(valid), strict_070_failures=0,
    )
    length = int(context["settings"]["target_length"])
    for route, pool in pools.items():
        if len(pool["backbones"]) == 0:
            pool["backbones"] = np.empty((0, length, 4, 3), dtype=np.float64)
        assert pool["backbones"].shape == (pool["unique_count"], length, 4, 3), (pdb, route)
        assert np.isfinite(pool["backbones"]).all()
        assert all(len(seq) == length for seq in pool["sequences"])
    return pools


def select_cap10(order, backbones, k=20):
    selected, labels, backfilled, _ = e0.allocate_cluster_cap(
        list(map(int, order)), backbones, top_k=k, cap=10, radius=2.5, backfill=True)
    return selected, labels, sorted(backfilled)


def verify_cache_chunk(payload):
    pdb, sequences = payload
    records = e0._worker_verify_cache_chunk((pdb, list(sequences), None, None, list(map(str, CACHE_ROOTS))))
    for record in records:
        if record["status"] == "cached":
            record.update(provenance_status="saved_input_verified", input_protocol_verified=True)
            continue
        # Historical work inputs were cleaned after successful E0/E10 runs.
        for rejected in record.get("rejected", []):
            path = Path(rejected["directory"])
            if (rejected["reason"] != "Missing saved AF3 input provenance" or
                    not any(path.is_relative_to(root.resolve()) for root in (paths.prediction_cache(paths.EQUAL), paths.prediction_cache(paths.SCALING)))):
                continue
            try:
                receptor_sequence = e0._get_target_payload(pdb)["sequences"][0]["protein"]["sequence"]
                verify_archived_models(path, record["sequence"], receptor_sequence)
            except Exception as error:
                rejected["content_check_error"] = str(error)
                continue
            record.update(status="cached", prediction_dir=str(path), cache_root=rejected["cache_root"],
                          sample_count=15, provenance_status="archived_input_unavailable", input_protocol_verified=False)
            break
    return records


def verify_archived_models(directory, peptide_sequence, receptor_sequence):
    """Validate archived model content independently of deleted job-input files."""
    af3 = baseline.v3_af3
    marker = read_json(directory / ".complete")
    if marker.get("sample_count") != len(af3.MODEL_GRID):
        raise ValueError("Incomplete archived AF3 model-grid marker")
    expected = {f"seed-{seed}_sample-{sample}" for seed, sample in af3.MODEL_GRID}
    observed = {p.name for p in directory.glob("seed-*_sample-*") if p.is_dir()}
    if observed != expected:
        raise ValueError("Unexpected archived AF3 seed/sample grid")
    for seed, sample in af3.MODEL_GRID:
        cif, confidence = af3._sample_files(directory / f"seed-{seed}_sample-{sample}")
        af3.read_model_sample(cif, peptide_sequence, receptor_sequence)
        af3.confidence(json.loads(af3.read_text(confidence)))


def parse_cache_chunk(payload):
    return baseline._worker_parse_af3(payload)
