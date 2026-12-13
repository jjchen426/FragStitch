"""Shared cache verification and primary-model parsing for paired predictions."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import experiment_paths as paths
import step1_audit_and_select as s1
import step2_run_af3_and_summarize as s2

# Extend read-only AF3 cache list with E0/E2 owned cache (read-only!)
PLAN03_READONLY_AF3_ROOTS: tuple[Path, ...] = (
    paths.prediction_cache(paths.EQUAL),
    *s1.READONLY_AF3_CACHE_ROOTS,
)

def verify_af3_cache_for_pairs(
    pairs_by_pdb: dict[str, set[str]],
    own_af3_cache: Path,
    own_work_dir: Path,
    workers: int = 16,
) -> dict[tuple[str, str], dict[str, Any]]:
    """Read-only verification across historical + E0/E2 + owned Plan03 AF3 caches."""
    tasks = []
    ro_strs = [str(p) for p in PLAN03_READONLY_AF3_ROOTS]
    for pdb, seqs in sorted(pairs_by_pdb.items()):
        seq_list = sorted(s for s in seqs if s and set(s) <= STANDARD_AA)
        for i in range(0, len(seq_list), 20):
            tasks.append((pdb, seq_list[i : i + 20], str(own_af3_cache), str(own_work_dir), ro_strs))

    cache_map: dict[tuple[str, str], dict[str, Any]] = {}
    if not tasks:
        return cache_map
    with ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as pool:
        for chunk in pool.map(s1._worker_verify_cache_chunk, tasks):
            for rec in chunk:
                cache_map[(rec["pdb"], rec["sequence"])] = rec
    return cache_map


def parse_cached_af3_predictions(
    cached_items_by_pdb: dict[str, list[tuple[str, str]]],
    dpep_manifest: dict[str, Any],
    workers: int = 16,
) -> dict[tuple[str, str], dict[str, Any]]:
    """Parse 15 AF3 models per unique cached (pdb, sequence) and align to canonical receptor frame."""
    chunks = []
    for pdb, items in sorted(cached_items_by_pdb.items()):
        matched_pairs = dpep_manifest[pdb]["matched_residue_pairs"]
        for i in range(0, len(items), 15):
            chunks.append((pdb, matched_pairs, items[i : i + 15]))

    parsed: dict[tuple[str, str], dict[str, Any]] = {}
    if not chunks:
        return parsed
    with ProcessPoolExecutor(max_workers=min(workers, len(chunks))) as pool:
        for chunk in pool.map(s2._worker_parse_af3_chunk, chunks):
            for rec in chunk:
                parsed[(rec["pdb"], rec["sequence"])] = rec
    return parsed
