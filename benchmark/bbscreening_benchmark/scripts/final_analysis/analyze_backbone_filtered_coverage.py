"""Filter existing complete 5mers by intrinsic geometry and remeasure coverage."""

from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import yaml
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[4]
import geometry_quality as quality
import plot_final_coverage as coverage
from compact_rmsd import whole_window_rmsds

MODELS = ("rfd", "rfd4", "boltzgen")
LABELS = {"rfd": "RFD", "rfd4": "RFD4_k16", "boltzgen": "BoltzGen"}
FLAGS = ("finite", "intraresidue_bonds_pass", "native_peptide_cn_pass",
         "native_peptide_geometry_pass", "self_sterics_pass", "full_backbone_pass")


def effective_bundle(path, update):
    bundle = coverage.load_bundle(path)
    _, sources = quality.load_sources(path)
    if update:
        coverage.overlay_bundle(bundle, coverage.load_bundle(update))
        _, changed = quality.load_sources(update)
        sources.update(changed)
    return bundle, sources


def counts(bundle):
    best = bundle["rmsd_A"].min(axis=(0, 1))
    return np.asarray([[coverage.covered_count(best, bundle, length, threshold)
                        for threshold in coverage.THRESHOLDS] for length in range(1, 6)])


def analyze_target(job):
    dataset, model, target, path, update, output, cache = job
    bundle, sources = effective_bundle(path, update)
    legacy = counts(bundle)
    metric_path = (cache / dataset / "k16" / f"{target}.npz" if model == "rfd4"
                   else output / "results/metrics" / dataset / model / f"{target}.npz")
    errors = []
    if model != "rfd4":
        _, errors = quality.measure_target((dataset, model, target, sources, str(metric_path)), allow_unknown=True)
    identities = [(hotspot, sample, path) for hotspot, source in sorted(sources.items())
                  for sample, path in enumerate(source["paths"])]
    with np.load(metric_path, allow_pickle=False) as data:
        for name, column in (("hotspot_id", 0), ("sample_index", 1), ("generated_path", 2)):
            np.testing.assert_array_equal(data[name], [item[column] for item in identities])
        flags = {key: data[key].reshape(len(sources), 100) for key in FLAGS}
    np.testing.assert_array_equal(bundle["hotspot_id"], sorted(sources))
    rescues, verified, references, mappings = [], 0, {}, {}
    for hi, (hotspot, source) in enumerate(sorted(sources.items())):
        row = source["row"]
        reference_key = tuple(str(row.get(key, "")) for key in
                              ("reference_npz", "pdb_path", "receptor_chain", "peptide_chain", "retained_ranges"))
        if reference_key not in references:
            references[reference_key] = quality._reference(row, 5.0)
        receptor, native, records, edges = references[reference_key]
        assert records == bundle["metadata"]["native_records"]
        assert edges == bundle["metadata"]["peptide_edges"]
        mapping_path = row.get("model_residue_mapping")
        if mapping_path and mapping_path not in mappings:
            mappings[mapping_path] = quality.common.read_csv(mapping_path)
        # Recompute rejected UNK samples and one ordinary sample per target.
        selected = set(np.flatnonzero(bundle["status"][hi] != "ok"))
        if hi == 0:
            selected.add(0)
        for sample in sorted(selected):
            if not flags["finite"][hi, sample]:
                continue
            backbone, fit, sequence = quality.analysis.sample_backbone(
                source["paths"][sample], row, receptor, peptide_length=5, mapping=mappings.get(mapping_path), allow_unknown=True)
            assert np.isfinite(fit)
            values, _ = whole_window_rmsds(native, backbone, bundle)
            assert bool(flags["full_backbone_pass"][hi, sample]) == quality.validate_backbone(backbone)[0]
            if bundle["status"][hi, sample] == "ok":
                np.testing.assert_allclose(values, bundle["rmsd_A"][hi, sample], rtol=0, atol=1e-5)
                verified += 1
            else:
                assert "X" in sequence, "Unexpected reason for a previously invalid sample"
                bundle["rmsd_A"][hi, sample] = values
                bundle["status"][hi, sample] = "ok"
                rescues.append({"Target": target, "Hotspot": hotspot, "Sample": int(sample),
                                "Geometry_pass": bool(flags["full_backbone_pass"][hi, sample])})
    original = counts(bundle)
    bundle["rmsd_A"][~flags["full_backbone_pass"]] = np.inf
    filtered = counts(bundle)
    assert np.all(filtered <= original) and np.all(legacy <= original)
    return {"dataset": dataset, "model": model, "target": target, "hotspots": len(sources),
            "interface": int(bundle["interface"].sum()), "samples": len(sources) * 100,
            "flags": {key: int(value.sum()) for key, value in flags.items()},
            "counts": np.stack((legacy, original, filtered)), "rescues": rescues,
            "errors": errors, "verified": verified, "metrics": str(metric_path)}


def main(config_path):
    config = yaml.safe_load(Path(config_path).read_text())
    output, cache = ROOT / config["output"], ROOT / config["geometry_cache"]
    jobs, cohort = [], {}
    for dataset, folders in config["datasets"].items():
        pools = {model: {p.parent.name: p for p in (ROOT / folders[model]).glob("*/complete_rmsd.npz")}
                 for model in MODELS}
        updates = {p.parent.name: p for p in (ROOT / config["rfd4_updates"][dataset]).glob("*/complete_rmsd.npz")}
        shared = sorted(set.intersection(*(set(pool) for pool in pools.values())))
        assert shared
        cohort[dataset] = {"targets": shared, "excluded": {
            model: sorted(set(pool) - set(shared)) for model, pool in pools.items()}, "sources": {}}
        endpoints = {model: {row["Target"]: row for row in quality.common.read_csv(ROOT / folders[model] / "coverage.csv")}
                     for model in MODELS}
        for target in shared:
            bundles = []
            for model in MODELS:
                path = pools[model][target]
                update = updates.get(target) if model == "rfd4" else None
                coverage.check_endpoint(coverage.load_bundle(path), endpoints[model][target])
                bundle, sources = effective_bundle(path, update)
                meta = bundle["metadata"]
                assert meta["complete_budget"] and meta["generated_length"] == 5 and meta["model"] == model
                if model == "rfd4":
                    assert meta["settings"]["rfd4"].get("bb_ca_tsr_k", 16) == 16
                bundles.append((bundle, sources))
                jobs.append((dataset, model, target, path, update, output, cache))
                cohort[dataset]["sources"][f"{model}/{target}"] = {
                    "original": str(path), "replacement": str(update) if update else None,
                    "interface": int(bundle["interface"].sum()), "hotspots": len(sources)}
            reference, original_sources = bundles[0]
            for bundle, sources in bundles[1:]:
                for key in (*coverage.WINDOW_KEYS, "hotspot_id"):
                    np.testing.assert_array_equal(reference[key], bundle[key])
                for key in ("complex_id", "native_records", "peptide_edges"):
                    assert reference["metadata"][key] == bundle["metadata"][key]
                for hotspot, source in sources.items():
                    left, right = original_sources[hotspot]["row"], source["row"]
                    assert left["receptor_sequence"] == right["receptor_sequence"]
                    assert coverage.retained_indices(left) == coverage.retained_indices(right)
                    assert json.loads(left.get("segments_json") or "[]") == json.loads(right.get("segments_json") or "[]")
    quality.write_json(output / "settings.json", dict(config, geometry=quality.GEOMETRY_SETTINGS,
                       coverage_thresholds_A=coverage.THRESHOLDS, sample_budget_per_hotspot=100,
                       backbone_only_unk=True, receptor_geometry_filter=False))
    quality.write_json(output / "cohort.json", cohort)
    started = quality.timestamp()
    results = []
    with ProcessPoolExecutor(max_workers=config["workers"]) as pool:
        futures = [pool.submit(analyze_target, job) for job in jobs]
        for future in as_completed(futures):
            row = future.result()
            results.append(row)
            print(f"{len(results)}/{len(jobs)} {row['dataset']} {row['model']} {row['target']} "
                  f"passed={row['flags']['full_backbone_pass']}/{row['samples']}", flush=True)
            quality.write_json(output / "run.json", {"status": "running", "started": started,
                               "completed": len(results), "total": len(jobs)})
    results.sort(key=lambda row: (row["dataset"], row["model"], row["target"]))
    for dataset in config["datasets"]:
        geometry_rows, check_rows, coverage_rows, target_rows, rescues = [], [], [], [], []
        for model in MODELS:
            subset = [row for row in results if row["dataset"] == dataset and row["model"] == model]
            samples = sum(row["samples"] for row in subset)
            passed = sum(row["flags"]["full_backbone_pass"] for row in subset)
            geometry_rows.append({"Model": LABELS[model], "Targets": len(subset), "Samples": samples,
                                  "Readable": sum(row["flags"]["finite"] for row in subset),
                                  "Passed": passed, "Pass_pct": 100 * passed / samples})
            for flag in FLAGS:
                n = sum(row["flags"][flag] for row in subset)
                check_rows.append({"Model": LABELS[model], "Check": flag, "Passed": n,
                                   "Samples": samples, "Pass_pct": 100 * n / samples})
            fractions = np.stack([100 * row["counts"] / row["interface"] for row in subset])
            mean = fractions.mean(axis=0)
            for li, length in enumerate(range(1, 6)):
                for ti, threshold in enumerate(coverage.THRESHOLDS):
                    if length == 1 and threshold == 2.5:
                        continue
                    original, filtered = mean[1:, li, ti]
                    coverage_rows.append({"Model": LABELS[model], "Length": length, "RMSD_A": threshold,
                                          "Original_pct": original, "Filtered_pct": filtered,
                                          "Loss_pp": original - filtered})
                    for row, fraction in zip(subset, fractions):
                        target_rows.append({"Model": LABELS[model], "Target": row["target"],
                                            "Length": length, "RMSD_A": threshold,
                                            "Original_pct": fraction[1, li, ti], "Filtered_pct": fraction[2, li, ti]})
            rescues.extend(item for row in subset for item in row["rescues"])
        folder = output / "results" / dataset
        for name, rows in (("geometry", geometry_rows), ("geometry_checks", check_rows),
                           ("coverage", coverage_rows), ("target_coverage", target_rows), ("unk_samples", rescues)):
            quality.write_rows(folder / f"{name}.csv", rows)
    np.savez_compressed(output / "results/coverage_counts.npz",
                        dataset=[row["dataset"] for row in results], model=[row["model"] for row in results],
                        target=[row["target"] for row in results], interface=[row["interface"] for row in results],
                        counts=np.stack([row["counts"] for row in results]),
                        stages=["legacy_cached", "backbone_only", "geometry_filtered"],
                        lengths=np.arange(1, 6), thresholds_A=coverage.THRESHOLDS)
    quality.write_json(output / "results/verification.json", {
        "target_results": [{key: value for key, value in row.items() if key != "counts"} for row in results],
        "checks": ["Original endpoint agreement", "Shared reference, hotspots, crop and budget",
                   "Geometry cache sample and path identity", "Ordinary-sample RMSD recomputation",
                   "Geometry scalar/vector agreement", "Filtered coverage cannot exceed original"]})
    quality.write_json(output / "run.json", {"status": "complete", "started": started,
                       "finished": quality.timestamp(), "completed": len(results), "total": len(jobs)})

