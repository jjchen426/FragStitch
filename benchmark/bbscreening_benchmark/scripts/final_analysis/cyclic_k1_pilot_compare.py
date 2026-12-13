"""Compare completed bb_ca k=1 samples with the current full-budget pools."""

from collections import defaultdict
from pathlib import Path
import argparse
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
sys.path.insert(0, str(HERE.parent / "benchmark_model"))
from benchmark_common import read_csv, write_csv
from run_benchmark import read_config

CACHE = ROOT / "runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history/_work/sampling_comparison_20261123"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args()
    config = read_config(args.config)
    assert config["peptide_length"] == 5 and config["samples_per_hotspot"] == 100
    output = Path(config["output_dir"])
    sites = defaultdict(set)
    for row in read_csv(Path(config["inputs_dir"]) / "hotspots_mapping.csv"):
        sites[row["complex_id"]].add(row["hotspot_id"])
    source_rows = read_csv(CACHE / "sources.csv")
    records = []
    with np.load(CACHE / "per_sample_rmsd.npz") as cache:
        for cid, hotspots in sites.items():
            current_file = output / "results/analysis" / cid / "coverage.csv"
            current = {
                float(r["threshold_A"]): r for r in read_csv(current_file)
                if int(r["prefix"]) == 100 and int(r["min_run_length"]) == 1
            }
            arrays = {model: cache[f"cyclic|{model}|5|{cid}"] for model in ("rfd4", "rfd")}
            denominator = arrays["rfd4"].shape[2]
            provenance = {}
            for model, array in arrays.items():
                assert array.shape == (len(hotspots), 100, denominator), (cid, model, array.shape)
                sources = [r for r in source_rows if r["dataset"] == "cyclic"
                           and r["model"] == model and r["length"] == "5" and r["complex_id"] == cid]
                assert len(sources) == len(hotspots) and {r["hotspot_id"] for r in sources} == hotspots
                assert all(int(r["valid_samples"]) == 100 for r in sources), (cid, model)
                provenance[model] = ";".join(sorted({r["source"] for r in sources}))
            for threshold in (1.0, 1.5, 2.0):
                row = current[threshold]
                assert row["complete_budget"] == "True", (cid, threshold, "incomplete budget")
                assert int(row["interface_residues"]) == denominator, (cid, "reference denominator")
                assert int(row["hotspots"]) == int(row["analyzed_hotspots"]) == len(hotspots)
                assert int(row["planned_samples"]) == int(row["output_count"]) == 100 * len(hotspots)
                covered = int(row["covered_interface_residues"])
                assert 0 <= covered <= denominator
                old = {model: int((array < threshold).any(axis=(0, 1)).sum())
                       for model, array in arrays.items()}
                records.append({
                    "complex_id": cid, "threshold_A": threshold, "prefix": 100, "min_run_length": 1,
                    "hotspots": len(hotspots), "interface_residues": denominator,
                    "planned_samples": 100 * len(hotspots), "new_valid_samples": int(row["valid_count"]),
                    "rfd_covered": old["rfd"], "rfd_coverage": old["rfd"] / denominator,
                    "rfd4_default_covered": old["rfd4"], "rfd4_default_coverage": old["rfd4"] / denominator,
                    "rfd4_bb_k1_covered": covered, "rfd4_bb_k1_coverage": covered / denominator,
                    "change_vs_rfd4_default_pp": 100 * (covered - old["rfd4"]) / denominator,
                    "change_vs_rfd_pp": 100 * (covered - old["rfd"]) / denominator,
                    "baseline_cache": str(CACHE / "per_sample_rmsd.npz"),
                    "baseline_sources": str(CACHE / "sources.csv"),
                    "rfd_source_pools": provenance["rfd"], "rfd4_default_source_pools": provenance["rfd4"],
                    "new_coverage_source": str(current_file),
                })
    destination = output / "results/review/temperature_comparison.csv"
    destination.parent.mkdir(parents=True, exist_ok=True)
    write_csv(destination, records)
    print(f"Saved {len(records)} comparison rows to {destination}")


if __name__ == "__main__":
    main()
