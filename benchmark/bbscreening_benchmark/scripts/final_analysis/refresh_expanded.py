"""Refresh geometry-filtered caches and final exports for expanded historical runs."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import shutil
import sys

import numpy as np

REPOSITORY = Path(__file__).resolve().parents[5]
sys.path.insert(0, str(REPOSITORY / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model"))

from export_final import MODELS, _validate_hotspot, complete_target_jobs, expected_targets, export_final
from geometric_filter import filter_run, filter_target

def import_partial_diagnostics(root, supplement):
    """Import partial caches after complete_target_jobs validates source settings."""
    for source in sorted((supplement / "results/analysis_filtered").glob("*/complete_rmsd.npz")):
        with np.load(source, allow_pickle=False) as bundle:
            metadata = json.loads(str(bundle["metadata_json"]))
            if metadata["complete_budget"] or np.all(bundle["geometry_status"] == "missing"):
                continue
            model, target = metadata["model"], metadata["complex_id"]
            expected = expected_targets(root, model)[target]
            for row in metadata["task_rows"]:
                if row["complex_id"] != target:
                    raise ValueError(f"Partial cache target differs from task: {source}")
                _validate_hotspot(row, expected[row["hotspot_id"]], model, source)
            destination = root / "results/analysis_filtered" / target / "complete_rmsd.npz"
            with np.load(destination, allow_pickle=False) as base:
                if np.any(base["geometry_status"] != "missing"):
                    raise ValueError(f"Base cache already has generated samples: {destination}")
        temporary = destination.with_suffix(".npz.tmp")
        shutil.copyfile(source, temporary)
        temporary.replace(destination)
        print(f"PARTIAL {model}/{target}: imported {source}", flush=True)


def refresh(relative, supplement=None):
    root = REPOSITORY / "runs/rfdscreening" / relative
    if supplement is not None:
        supplement = REPOSITORY / "runs/rfdscreening" / supplement
    print(f"START {relative}", flush=True)
    for source in (root, supplement) if supplement else (root,):
        for model in MODELS:
            directory = source / "_work" / model
            if directory.is_dir():
                print(f"FILTER {directory}", flush=True)
                filter_run(source, workers=32, model=model)
    if supplement:
        jobs = [job for job in complete_target_jobs(root, [supplement])
                if any(path.is_relative_to(supplement) for path in job[3])]
        print(f"MERGE {relative}: {len(jobs)} complete supplemented targets", flush=True)
        with ProcessPoolExecutor(max_workers=32) as executor:
            futures = [executor.submit(filter_target, *job, sorted(expected_targets(root, job[1])[job[2]]))
                       for job in jobs]
            for future in as_completed(futures):
                print(future.result(), flush=True)
        import_partial_diagnostics(root, supplement)
    destination = REPOSITORY / "final/rfdscreening" / relative
    destination = destination.with_name(destination.name + "_filtered")
    export_final(root, destination, filtered=True)
    print(f"COMPLETE {relative}: {destination}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", required=True, help="Run path relative to runs/rfdscreening")
    parser.add_argument("--supplement-run", help="Optional same-condition run relative to runs/rfdscreening")
    args = parser.parse_args()
    refresh(args.run, args.supplement_run)
