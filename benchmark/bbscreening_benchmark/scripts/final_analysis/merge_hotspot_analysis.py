"""Merge revised hotspot caches and export analysis without generation task changes."""

import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmark_model"))
from export_final import (COVERAGE, RECALL, RESIDUE, WINDOW, WINDOW_COVERAGE,
                          _number, _percent, _replace_csv)
from plot_final_coverage import overlay_bundle

SAMPLE_KEYS = ("rmsd_A", "best_generated_start", "receptor_rmsd_A", "status",
               "error", "generated_path", "sequence")


def read_bundle(path):
    with np.load(path, allow_pickle=False) as source:
        return {key: source[key] for key in source.files}


def merge_bundles(original, revised, revised_hotspots, *, original_source="", revised_source=""):
    """Replace complete hotspot axes, preserving original hotspot and sample order."""
    expected = set(revised_hotspots)
    old_ids = original["hotspot_id"].tolist()
    if len(old_ids) != len(set(old_ids)) or not expected <= set(old_ids):
        raise ValueError("Original membership is duplicated or lacks revised hotspots")
    supplied = revised is not None
    if revised is None:
        if expected:
            raise ValueError("Revised cache is missing; old samples cannot fill revised hotspots")
        revised = original
    new_ids = revised["hotspot_id"].tolist()
    if supplied and (len(new_ids) != len(set(new_ids)) or set(new_ids) != expected):
        raise ValueError("Revised cache membership differs from the explicit revised hotspot list")
    if set(original) != set(revised):
        raise ValueError("Cache array schemas differ, including geometry filtering")
    left, right = [json.loads(str(bundle["metadata_json"])) for bundle in (original, revised)]
    if left.get("geometry_filter") != right.get("geometry_filter"):
        raise ValueError("Geometry filter definitions differ")
    for bundle, meta, ids in ((original, left, old_ids), (revised, right, new_ids)):
        shape = (len(ids), len(bundle["sample_index"]))
        if len(meta["task_rows"]) != len(ids) or len(meta["task_paths"]) != len(ids):
            raise ValueError("Task metadata dimensions disagree with hotspot membership")
        if [row["hotspot_id"] for row in meta["task_rows"]] != ids:
            raise ValueError("Task metadata order differs from hotspot order")
        if shape[1] != meta["settings"]["samples_per_hotspot"]:
            raise ValueError("Sample slots disagree with declared budget")
        for key in SAMPLE_KEYS + (("geometry_status",) if "geometry_status" in bundle else ()):
            expected_shape = (*shape, len(bundle["window_length"])) if key in ("rmsd_A", "best_generated_start") else shape
            if bundle[key].shape != expected_shape:
                raise ValueError(f"Per-sample array dimensions disagree: {key}")
    merged = {key: value.copy() for key, value in original.items()}
    if expected:
        # Reuse the plotting checks for reference, model settings, and receptor identity.
        overlay_bundle({**merged, "metadata": left}, {**revised, "metadata": right})
    rows = {row["hotspot_id"]: (row, path) for row, path in zip(right["task_rows"], right["task_paths"])}
    positions = {hotspot: index for index, hotspot in enumerate(new_ids)}
    keys = SAMPLE_KEYS + (("geometry_status",) if "geometry_status" in original else ())
    for key in keys:
        # Stacking promotes string widths so revised paths and errors cannot truncate.
        merged[key] = np.stack([revised[key][positions[h]] if h in expected else original[key][i]
                                for i, h in enumerate(old_ids)])
    if "filter_rows" in merged:
        merged["filter_rows"] = np.concatenate([
            (revised if h in expected else original)["filter_rows"][
                (revised if h in expected else original)["filter_rows"][:, 0] == h]
            for h in old_ids])
    metadata = dict(left)
    metadata["task_rows"] = [rows[h][0] if h in expected else left["task_rows"][i] for i, h in enumerate(old_ids)]
    metadata["task_paths"] = [rows[h][1] if h in expected else left["task_paths"][i] for i, h in enumerate(old_ids)]
    metadata["merge_sources"] = [
        {"cache": original_source, "hotspots": [h for h in old_ids if h not in expected], "metadata": left},
        {"cache": revised_source, "hotspots": [h for h in old_ids if h in expected], "metadata": right}]
    metadata["merge_sources"] = [source for source in metadata["merge_sources"] if source["hotspots"]]
    metadata["complete_budget"] = not bool(np.any(merged["status"] == "missing"))
    merged["rmsd_A"][merged["status"] != "ok"] = np.inf
    merged["best_generated_start"][merged["status"] != "ok"] = -1
    merged["window_min_rmsd"] = merged["rmsd_A"].min(axis=(0, 1))
    merged["residue_min_rmsd"] = merged["window_min_rmsd"][merged["window_length"] == 1]
    merged["metadata_json"] = np.asarray(json.dumps(metadata))
    return merged


def export_caches(source, destination):
    """Export one model's merged caches with the existing final metric definitions."""
    source, destination = Path(source), Path(destination)
    coverage, recall, window_coverage, filter_summary = [], [], [], []
    for cache in sorted(source.glob("*/complete_rmsd.npz")):
        bundle = read_bundle(cache)
        metadata = json.loads(str(bundle["metadata_json"]))
        cid = metadata["complex_id"]
        target = destination / cid
        target.mkdir(parents=True, exist_ok=True)
        if "geometry_status" in bundle:
            from geometric_filter import FILTER_FIELDS, SUMMARY_FIELDS, THRESHOLDS, summary_rows
            if metadata["geometry_filter"]["thresholds"] != THRESHOLDS:
                raise ValueError(f"Geometry thresholds differ: {cache}")
            _replace_csv(target / "filter.csv", [dict(zip(FILTER_FIELDS, row)) for row in bundle["filter_rows"]], FILTER_FIELDS)
            filter_summary.extend(summary_rows(bundle, cid))
        if not metadata["complete_budget"]:
            for name in ("residue_min_rmsd.csv", "window_min_rmsd.csv", "complete_rmsd.npz"):
                (target / name).unlink(missing_ok=True)
            continue
        records = metadata["native_records"]
        interface = np.asarray([r["is_interface"] in (True, "True") for r in records])
        lengths, indices, counts = [bundle[k] for k in ("window_length", "native_indices", "interface_count")]
        best_residue, best_window = bundle["residue_min_rmsd"], bundle["window_min_rmsd"]
        _replace_csv(target / "residue_min_rmsd.csv", [dict(zip(RESIDUE, [r["native_index"],
            f"{r['chain']}:{r['source_residue']}{r.get('source_insertion_code', '')}:{r.get('resname', r['amino_acid'])}",
            int(interface[i]), _number(best_residue[i])])) for i, r in enumerate(records)], RESIDUE)
        _replace_csv(target / "window_min_rmsd.csv", [dict(zip(WINDOW, [int(length), int(indices[i, 0]) + 1,
            int(indices[i, length - 1]) + 1, int(counts[i]), _number(best_window[i])]))
            for i, length in enumerate(lengths) if length >= 2], WINDOW)
        output = target / "complete_rmsd.npz"
        if not output.exists() or not os.path.samefile(cache, output):
            temporary = output.with_name(output.name + ".tmp")
            temporary.unlink(missing_ok=True)
            try:
                os.link(cache, temporary)
            except OSError:
                shutil.copyfile(cache, temporary)
            temporary.replace(output)
        coverage.append(dict(zip(COVERAGE, [cid, int(interface.sum()),
            *[_percent(best_residue[interface], t) for t in (1.0, 1.5, 2.0)]])))
        for length in sorted(set(lengths.tolist()) - {1}):
            values = best_window[(lengths == length) & (counts > 0)]
            recall.append(dict(zip(RECALL, [cid, length, *[_percent(values, t) for t in (1.0, 1.5, 2.0, 2.5)]])))
            if "geometry_status" in bundle:
                fractions = []
                for threshold in (1.0, 1.5, 2.0, 2.5):
                    positions = np.unique(indices[(lengths == length) & (best_window < threshold), :length])
                    fractions.append(100 * float(interface[positions].sum()) / interface.sum() if interface.any() else "")
                window_coverage.append(dict(zip(WINDOW_COVERAGE, [cid, length, *fractions])))
    destination.mkdir(parents=True, exist_ok=True)
    _replace_csv(destination / "coverage.csv", coverage, COVERAGE)
    _replace_csv(destination / "recall.csv", recall, RECALL)
    if filter_summary:
        _replace_csv(destination / "filter_summary.csv", filter_summary, SUMMARY_FIELDS)
        _replace_csv(destination / "window_coverage.csv", window_coverage, WINDOW_COVERAGE)
    return len(coverage)


def merge_caches(original, revised, revised_mapping, destination):
    """Merge model-level directories using an explicit complex_id/hotspot_id CSV."""
    original, revised, destination = map(Path, (original, revised, destination))
    if destination.resolve() in (original.resolve(), revised.resolve()):
        raise ValueError("Merged destination must differ from source cache directories")
    with Path(revised_mapping).open(newline="") as handle:
        revised_rows = list(csv.DictReader(handle))
    expected = {}
    for row in revised_rows:
        hotspots = expected.setdefault(row["complex_id"], [])
        if row["hotspot_id"] in hotspots:
            raise ValueError(f"Duplicate revised hotspot: {row['complex_id']}/{row['hotspot_id']}")
        hotspots.append(row["hotspot_id"])
    paths = sorted(original.glob("*/complete_rmsd.npz"))
    if not paths or set(expected) - {p.parent.name for p in paths}:
        raise ValueError("Original caches do not cover the revised target list")
    for source in paths:
        cid = source.parent.name
        changed = revised / cid / "complete_rmsd.npz"
        bundle = merge_bundles(read_bundle(source), read_bundle(changed) if changed.exists() else None,
                               expected.get(cid, []), original_source=str(source), revised_source=str(changed))
        target = destination / cid / "complete_rmsd.npz"
        target.parent.mkdir(parents=True, exist_ok=True)
        temporary = target.with_name(target.name + ".tmp")
        with temporary.open("wb") as handle:
            np.savez_compressed(handle, **bundle)
        temporary.replace(target)
    return len(paths)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", type=Path, required=True, help="Original complete model cache directory")
    parser.add_argument("--revised", type=Path, required=True, help="Revised subset model cache directory")
    parser.add_argument("--revised-mapping", type=Path, required=True, help="CSV containing complex_id and hotspot_id")
    parser.add_argument("--destination", type=Path, required=True, help="Merged model cache directory")
    parser.add_argument("--export", type=Path, help="Optional final model directory")
    args = parser.parse_args()
    count = merge_caches(args.original, args.revised, args.revised_mapping, args.destination)
    print(f"Merged {count} target caches into {args.destination}")
    if args.export:
        print(f"Exported {export_caches(args.destination, args.export)} complete targets into {args.export}")


if __name__ == "__main__":
    main()
