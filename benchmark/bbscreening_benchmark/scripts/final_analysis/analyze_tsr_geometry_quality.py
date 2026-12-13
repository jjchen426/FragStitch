"""Compare intrinsic backbone geometry of existing raw RFD4 k1 and k16 5mers."""

from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import argparse
import yaml
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[5]
sys.path.insert(0, str(ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/final_analysis"))
from geometry_quality import GEOMETRY_SETTINGS, load_sources, measure_target, timestamp, write_json, write_rows


def aggregate(rows):
    counts, distributions = {}, {}
    bond_bounds = {"n_ca_A": (1.35, 1.55), "ca_c_A": (1.40, 1.65),
                   "c_o_A": (1.15, 1.35), "c_n_A": (1.20, 1.45)}
    flag_names = ("finite", "intraresidue_bonds_pass", "native_peptide_cn_pass", "native_peptide_geometry_pass",
                  "self_sterics_pass", "full_backbone_pass")
    metric_names = ("n_ca_A", "ca_c_A", "c_o_A", "c_n_A", "ca_ca_A", "alpha_degrees", "beta_degrees",
                    "omega_degrees", "tau_c_degrees")
    for dataset in ("linear", "cyclic", "all"):
        for condition in ("k16", "k1"):
            subset = [row for row in rows if row["condition"] == condition
                      and (dataset == "all" or row["dataset"] == dataset)]
            samples = sum(row["samples"] for row in subset)
            key = f"{dataset}/{condition}"
            counts[key] = {"targets": len(subset), "hotspots": sum(row["hotspots"] for row in subset),
                           "samples": samples, "read_errors": sum(row["read_errors"] for row in subset)}
            for flag in flag_names:
                count = sum(row[flag] for row in subset)
                counts[key][flag] = count
                counts[key][flag + "_pct"] = 100 * count / samples
                counts[key][flag + "_target_mean_pct"] = float(np.mean([100 * row[flag] / row["samples"] for row in subset]))
            values = {metric: [] for metric in metric_names}
            for row in subset:
                with np.load(row["metrics_path"], allow_pickle=False) as data:
                    for metric in metric_names:
                        array = data[metric].reshape(-1)
                        values[metric].append(array[np.isfinite(array)])
            distributions[key] = {}
            for metric, arrays in values.items():
                array = np.concatenate(arrays)
                if metric == "omega_degrees":
                    array = np.minimum(np.abs((array + 180) % 360 - 180), np.abs(array % 360 - 180))
                    metric = "omega_nearest_cis_trans_deviation_degrees"
                elif metric == "tau_c_degrees":
                    array = np.abs(array % 360 - 180)
                    metric = "tau_c_deviation_degrees"
                quantiles = np.quantile(array, [0, .01, .05, .5, .95, .99, 1])
                distributions[key][metric] = dict(zip(("min", "p01", "p05", "median", "p95", "p99", "max"), quantiles.tolist()))
                distributions[key][metric].update(count=len(array), mean=float(array.mean()), std=float(array.std()))
                if metric in bond_bounds:
                    lower, upper = bond_bounds[metric]
                    passed = int(np.count_nonzero((array >= lower) & (array <= upper)))
                    distributions[key][metric].update(allowed_range=list(bond_bounds[metric]), passed=passed,
                                                       pass_pct=100 * passed / len(array))
    return counts, distributions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args()
    config = yaml.safe_load(args.config.read_text())
    output = ROOT / config["output"]
    output.mkdir(parents=True, exist_ok=True)
    write_json(output / "settings.json", dict(config, geometry=GEOMETRY_SETTINGS,
               scope="Original standalone linear5mer backbone, including its four native peptide bonds and self sterics"))
    jobs, cohort = [], []
    for dataset, paths in config["datasets"].items():
        pools = {name: {path.parent.name: path for path in (ROOT / folder).glob("*/complete_rmsd.npz")}
                 for name, folder in paths.items()}
        assert set(pools["k1"]) == set(pools["k16"])
        for target in sorted(pools["k1"]):
            meta1, k1 = load_sources(pools["k1"][target])
            meta16, k16 = load_sources(pools["k16"][target])
            replacements = {}
            if target in pools["k16_updates"]:
                _, replacements = load_sources(pools["k16_updates"][target])
                assert set(replacements) <= set(k16)
                k16.update(replacements)
            assert set(k1) == set(k16)
            assert meta1["settings"]["rfd4"]["bb_ca_tsr_k"] == 1
            assert meta16["settings"]["rfd4"].get("bb_ca_tsr_k", 16) == 16
            assert meta1["native_records"] == meta16["native_records"]
            for hotspot in k1:
                for field in ("hotspot_atoms", "receptor_sequence"):
                    assert k1[hotspot]["row"][field] == k16[hotspot]["row"][field]
            for condition, sources in (("k16", k16), ("k1", k1)):
                destination = output / "results" / "metrics" / dataset / condition / f"{target}.npz"
                jobs.append((dataset, condition, target, sources, str(destination)))
            cohort.append({"dataset": dataset, "target": target, "hotspots": len(k1),
                           "samples_per_condition": len(k1) * 100, "k16_replaced_hotspots": len(replacements),
                           "sources": {condition: {hotspot: source["cache"] for hotspot, source in sources.items()}
                                       for condition, sources in (("k16", k16), ("k1", k1))}})
    write_json(output / "cohort.json", cohort)
    run = {"status": "running", "started": timestamp(), "tasks": len(jobs), "completed_tasks": 0}
    write_json(output / "run.json", run)
    rows, failures = [], []
    started = time.monotonic()
    try:
        with ProcessPoolExecutor(max_workers=config["workers"]) as executor:
            futures = {executor.submit(measure_target, job): job[:3] for job in jobs}
            for future in as_completed(futures):
                row, errors = future.result()
                rows.append(row)
                failures.extend(dict(error, dataset=row["dataset"], condition=row["condition"], target=row["target"]) for error in errors)
                run.update(completed_tasks=len(rows), updated=timestamp())
                write_json(output / "run.json", run)
                print(json.dumps({key: row[key] for key in ("dataset", "condition", "target", "samples", "read_errors", "intraresidue_bonds_pass", "full_backbone_pass")}), flush=True)
        rows.sort(key=lambda row: (row["dataset"], row["condition"], row["target"]))
        write_rows(output / "results" / "target_summary.csv", rows)
        write_json(output / "results" / "read_errors.json", failures)
        counts, distributions = aggregate(rows)
        write_json(output / "results" / "summary.json", {"counts": counts, "distributions": distributions})
        write_rows(output / "results" / "comparison.csv",
                   [dict(dataset=key.split("/")[0], condition=key.split("/")[1], **values)
                    for key, values in counts.items()])
        run.update(status="complete", finished=timestamp(), seconds=time.monotonic() - started,
                   samples=sum(row["samples"] for row in rows), read_errors=len(failures))
    except Exception as error:
        run.update(status="failed", error=repr(error), updated=timestamp())
        raise
    finally:
        write_json(output / "run.json", run)
    print(json.dumps(counts, indent=2), flush=True)


if __name__ == "__main__":
    main()
