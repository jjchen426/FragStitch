"""Evaluate one uniformly drawn contiguous 5mer per generated RFD4 fragment."""

from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "scripts/benchmark_model"))
import analysis
import benchmark_common as common
import compact_rmsd
from summarize import summarize

METRICS = ["L1_coverage_pct", "L5_coverage_pct", "L5_recall_pct"]


def reduce_hits(hits, selected):
    """Union over samples after choosing one offset per sample, shared by all endpoints."""
    return hits[np.arange(len(hits)), selected].any(axis=0)


def one_target(cohort, length, bundle, seed, draws):
    target = bundle.parent.name
    with np.load(bundle, allow_pickle=False) as arrays:
        meta = json.loads(str(arrays["metadata_json"]))
        slots = arrays["geometry_status"] == "passed"
        paths = arrays["generated_path"]
        lengths = arrays["window_length"]
        interface_window = arrays["interface_count"] > 0
        one = (lengths == 1) & interface_window
        five = (lengths == 5) & interface_window
        indices = arrays["native_indices"]
        iface = indices[one, 0]
        windows = indices[five, :5]
        best = arrays["rmsd_A"]
        full_l1 = best[:, :, one] < 1.5
        full_l5 = best[:, :, five] < 2.5
        hotspots = tuple(arrays["hotspot_id"].tolist())
        if meta["generated_length"] != length or not np.array_equal(arrays["sample_index"], np.arange(100)):
            raise ValueError(f"Unexpected length or sample budget: {bundle}")

    rows = meta["task_rows"]
    receptor, native, _, _ = compact_rmsd._reference(rows[0], 5.0)
    membership = (windows[:, :, None] == iface).any(axis=1)
    if not len(iface) or not len(windows):
        raise ValueError(f"No native interface denominator: {bundle}")
    # A fragment whose best offset misses both thresholds contributes zero for every draw.
    eligible = slots & (full_l1.any(axis=2) | full_l5.any(axis=2))
    offsets = length - 4
    n_iface = len(iface)
    hits = np.zeros((int(eligible.sum()), offsets, 2 * n_iface + len(windows)), dtype=bool)
    positions = np.arange(offsets)[:, None, None] + np.arange(5)
    mappings = {}
    for i, (hotspot, sample) in enumerate(zip(*np.nonzero(eligible))):
        row = rows[hotspot]
        key = row.get("model_residue_mapping")
        if key and key not in mappings:
            mappings[key] = common.read_csv(key)
        xyz, _, _ = analysis.sample_backbone(
            str(paths[hotspot, sample]), row, receptor, peptide_length=length,
            mapping=mappings.get(key), allow_unknown=True,
        )
        squared = np.mean(np.sum((xyz[:, None] - native[None]) ** 2, axis=-1), axis=-1)
        single = np.lib.stride_tricks.sliding_window_view(squared[:, iface] < 1.5**2, 5, axis=0).any(axis=-1)
        matched = squared[positions, windows].mean(axis=-1) < 2.5**2
        if not (np.array_equal(single.any(axis=0), full_l1[hotspot, sample])
                and np.array_equal(matched.any(axis=0), full_l5[hotspot, sample])):
            raise ValueError(f"Full-window reconstruction mismatch: {bundle}/{hotspot}/{sample}")
        hits[i] = np.concatenate((single, matched @ membership, matched), axis=1)

    def percentages(values):
        return [100 * part.mean() for part in np.split(values, [n_iface, 2 * n_iface])]

    # For each native item, independent sample draws all miss with probability product(1-p).
    exact = percentages(1 - np.prod(1 - hits.mean(axis=1), axis=0))
    rng = np.random.default_rng([seed, int(cohort == "cyclic"), length, *target.encode("ascii")])
    simulations = np.empty((draws, len(METRICS)))
    for repeat in range(draws if offsets > 1 else 1):
        selected = rng.integers(offsets, size=slots.shape)[eligible]
        simulations[repeat] = percentages(reduce_hits(hits, selected))
    if offsets == 1:
        simulations[:] = simulations[0]
        np.testing.assert_allclose(simulations[0], exact)
    record = dict(cohort=cohort, length=length, target=target, native_length=len(native),
                  hotspots=len(hotspots), slots=slots.size, geometry_passed=int(slots.sum()),
                  coordinate_rechecks=int(eligible.sum()), interface_residues=n_iface,
                  native_interface_windows=len(windows), **dict(zip(METRICS, exact)))
    return record, simulations, hotspots


def main():
    cfg = yaml.safe_load((HERE / "config.yaml").read_text())
    source = (HERE / cfg["source_comparison"]).resolve()
    out = (HERE / cfg["output_dir"]).resolve()
    results = out / "results"
    results.mkdir(parents=True, exist_ok=True)
    jobs = []
    for cohort, entries in yaml.safe_load(source.read_text())["datasets"].items():
        sets = {}
        for entry in entries:
            length = entry["length"]
            if length not in cfg["generated_lengths"]:
                continue
            bundles = sorted((source.parent / entry["input"]).glob("*/complete_rmsd.npz"))
            sets[length] = {bundle.parent.name for bundle in bundles}
            jobs.extend((cohort, length, bundle, cfg["seed"], cfg["draws"]) for bundle in bundles)
        if (set(sets) != set(cfg["generated_lengths"]) or not sets[5]
                or any(targets != sets[5] for targets in sets.values())):
            raise ValueError(f"Incomplete matched cohort: {cohort}")
    common.write_yaml(out / "settings.yaml", dict(cfg, resolved_source=str(source), geometry_filter="whole fragment",
                      window_size=5, L1_RMSD_lt_A=1.5, L5_RMSD_lt_A=2.5, samples_per_hotspot=100))
    state = dict(status="running", started_at=datetime.now().astimezone().isoformat(), total_jobs=len(jobs))
    common.write_yaml(out / "run.yaml", state)
    frames, records, references = [], [], {}
    completed = 0
    try:
        with ProcessPoolExecutor(cfg["workers"]) as pool:
            tasks = [pool.submit(one_target, *job) for job in jobs]
            for task in as_completed(tasks):
                row, sims, hotspots = task.result()
                key = row["cohort"], row["target"]
                reference = hotspots, row["native_length"], row["interface_residues"], row["native_interface_windows"]
                if references.setdefault(key, reference) != reference:
                    raise ValueError(f"Reference/slot mismatch for {key}")
                records.append(row)
                frame = pd.DataFrame(sims, columns=METRICS)
                frames.append(frame.assign(cohort=key[0], target=key[1], length=row["length"], draw=np.arange(len(sims))))
                completed += 1
                if completed % 30 == 0 or completed == len(jobs):
                    print(f"{completed}/{len(jobs)} target-length pairs", flush=True)
        pd.DataFrame(records).sort_values(["cohort", "length", "target"]).to_csv(results / "targets.csv", index=False)
        pd.concat(frames).sort_values(["cohort", "length", "target", "draw"]).to_csv(
            results / "random_draws.csv.gz", index=False, float_format="%.8f")
        summarize(results, cfg, METRICS)
        state["status"] = "complete"
    except Exception as error:
        state.update(status="failed", error=str(error))
        raise
    finally:
        state.update(completed_jobs=completed, finished_at=datetime.now().astimezone().isoformat())
        common.write_yaml(out / "run.yaml", state)


if __name__ == "__main__":
    main()
