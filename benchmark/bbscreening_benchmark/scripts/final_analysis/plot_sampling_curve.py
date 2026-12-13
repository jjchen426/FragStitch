"""Plot five random subsamples of a model's complete-budget cohort."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "benchmark_model"))
from table_io import read_csv
import benchmark_common as common
import analysis
from run_benchmark import read_config


def coverage_rows(root, final, prefixes, thresholds, cohort=None, min_run_lengths=(1,),
                  seeds=(42, 43, 44, 45, 46), model="rfd4"):
    settings = common.read_run_settings(root)
    samples_per_hotspot = settings.get("samples_per_hotspot", 100)
    prefixes = analysis.analysis_prefixes({"samples_per_hotspot": samples_per_hotspot, "prefixes": prefixes})
    sites = defaultdict(set)
    for row in read_csv(common.model_mapping(root, model)):
        sites[row["complex_id"]].add(row["hotspot_id"])
    if cohort is None:
        cohort = [cid for cid in sites if (final / cid / "coverage.csv").exists()
                  and any(row["complete_budget"] == "True"
                          for row in read_csv(final / cid / "coverage.csv"))]
    assert cohort and len(cohort) == len(set(cohort))
    cohort = sorted(cohort)
    assert len(seeds) == 5 and len(set(seeds)) == 5
    generators = [np.random.default_rng(seed) for seed in seeds]
    stats = defaultdict(list)
    hotspot_count = sum(len(sites[cid]) for cid in cohort)
    for cid in cohort:
        case = final / cid
        previous = read_csv(case / "coverage.csv")
        assert all(row["complete_budget"] == "True" for row in previous)
        interface = sorted({int(row["native_index"])
                            for row in read_csv(case / "residue_coverage.csv")
                            if row["is_interface"] == "True"})
        assert interface
        positions = {index: position for position, index in enumerate(interface)}
        samples = [row for row in read_csv(case / "samples.csv")
                   if row["hotspot_id"] in sites[cid]]
        assert len({(row["hotspot_id"], int(row["sample_index"])) for row in samples}) == len(samples)
        assert len(samples) == len(sites[cid]) * samples_per_hotspot
        hotspots = {hotspot: index for index, hotspot in enumerate(sorted(sites[cid]))}
        errors = np.full((len(hotspots), samples_per_hotspot, len(min_run_lengths), len(interface)), np.inf)
        present = np.zeros((len(hotspots), samples_per_hotspot), dtype=bool)
        valid = np.zeros_like(present)
        for row in samples:
            hotspot, sample = hotspots[row["hotspot_id"]], int(row["sample_index"])
            assert 0 <= sample < samples_per_hotspot
            present[hotspot, sample] = row["status"] != "missing"
            valid[hotspot, sample] = row["status"] == "ok"
        for row in read_csv(case / "sample_residue_rmsd.csv.gz"):
            index = int(row["native_index"])
            if row["hotspot_id"] in sites[cid] and index in positions:
                sample = int(row["sample_index"])
                assert 0 <= sample < samples_per_hotspot
                position = positions[index]
                errors[hotspots[row["hotspot_id"]], sample, :, position] = [
                    float(row[f"best_run{length}_max_rmsd_A"]) for length in min_run_lengths]
        hotspot_indices = np.arange(len(hotspots))[:, None]
        for resample, generator in enumerate(generators, start=1):
            # One independent permutation per hotspot keeps all budgets and metrics paired.
            orders = np.stack([generator.permutation(samples_per_hotspot) for _ in hotspots])
            best = np.minimum.accumulate(errors[hotspot_indices, orders].min(axis=0), axis=0)
            output_counts = np.cumsum(present[hotspot_indices, orders].sum(axis=0))
            valid_counts = np.cumsum(valid[hotspot_indices, orders].sum(axis=0))
            for prefix in prefixes:
                for length_index, length in enumerate(min_run_lengths):
                    for threshold in thresholds:
                        covered = int(np.count_nonzero(best[prefix - 1, length_index] < threshold))
                        existing = [row for row in previous if int(row["prefix"]) == prefix
                                    and float(row["threshold_A"]) == threshold
                                    and int(row["min_run_length"]) == length]
                        if prefix == samples_per_hotspot and existing:
                            assert covered == int(existing[0]["covered_interface_residues"]), (cid, threshold, length)
                        stats[resample, prefix, threshold, length].append({
                            "covered": covered, "total": len(interface),
                            "output": int(output_counts[prefix - 1]),
                            "valid": int(valid_counts[prefix - 1]),
                        })
    rows = []
    for (resample, prefix, threshold, length), cases in stats.items():
        total = sum(case["total"] for case in cases)
        covered = sum(case["covered"] for case in cases)
        rows.append({
            "model": model, "scope": "complete_budget", "prefix": prefix,
            "resample": resample, "resample_seed": seeds[resample - 1],
            "threshold_A": threshold, "min_run_length": length, "complexes": len(sites),
            "included_complexes": len(cohort), "interface_residues": total,
            "covered_interface_residues": covered,
            "macro_coverage": sum(case["covered"] / case["total"] for case in cases) / len(cases),
            "micro_coverage": covered / total,
            "fully_covered_complexes": sum(case["covered"] == case["total"] for case in cases),
            "planned_samples": prefix * hotspot_count,
            "output_count": sum(case["output"] for case in cases),
            "valid_count": sum(case["valid"] for case in cases),
            "complex_ids": ";".join(sorted(cohort)),
        })
    return rows


def summarize_resamples(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row["prefix"], row["threshold_A"], row["min_run_length"]].append(row)
    summaries = []
    metrics = ("covered_interface_residues", "macro_coverage", "micro_coverage",
               "fully_covered_complexes", "output_count", "valid_count")
    for repeats in groups.values():
        assert len(repeats) == 5 and len({row["resample"] for row in repeats}) == 5
        row = {key: value for key, value in repeats[0].items()
               if key not in ("resample", "resample_seed")}
        row.update(resamples=5, resample_seeds=";".join(str(r["resample_seed"]) for r in repeats))
        for metric in metrics:
            values = [repeat[metric] for repeat in repeats]
            row[metric] = float(np.mean(values))
            if metric in ("macro_coverage", "micro_coverage"):
                row[f"{metric}_sd"] = 0.0 if np.ptp(values) == 0 else float(np.std(values, ddof=1))
        summaries.append(row)
    return summaries


def save_plot(rows, resamples, stem, *, continuous=False):
    prefixes = sorted({int(row["prefix"]) for row in rows})
    field = "min_run_length" if continuous else "threshold_A"
    values = sorted({int(row[field]) for row in rows}) if continuous else [2.5, 2.0, 1.5, 1.0]
    assert len(rows) == len(prefixes) * len(values)
    for data, path in ((rows, stem.with_suffix(".csv")),
                       (resamples, stem.with_name(stem.name + "_resamples.csv"))):
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(data[0]))
            writer.writeheader()
            writer.writerows(data)

    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "font.size": 10,
        "axes.labelsize": 11, "axes.titlesize": 13,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.8, "legend.frameon": False,
        "svg.fonttype": "none", "pdf.fonttype": 42,
    })
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    fig.subplots_adjust(left=0.12, right=0.96, bottom=0.16, top=0.87)
    colors = ["#236192", "#528779", "#9B743D", "#8A779F"]
    markers = ["o", "s", "^", "D"]
    for value, color, marker in zip(values, colors, markers):
        curve = sorted([row for row in rows if float(row[field]) == value],
                       key=lambda row: int(row["prefix"]))
        assert [int(row["prefix"]) for row in curve] == prefixes
        coverage = np.array([100 * float(row["macro_coverage"]) for row in curve])
        spread = np.array([100 * float(row["macro_coverage_sd"]) for row in curve])
        assert all(left <= right for left, right in zip(coverage, coverage[1:]))
        ax.fill_between(prefixes, coverage - spread, coverage + spread, color=color, alpha=0.16, linewidth=0)
        ax.plot(prefixes, coverage, color=color, marker=marker, markersize=5,
                linewidth=2.2 if value == values[0] else 1.6,
                label=f"{value} residues" if continuous else f"RMSD < {value:.1f} Å")
    lower = 40 if continuous else 50
    ax.set(xlim=(0, 1.07 * max(prefixes)), ylim=(lower, 104), xticks=prefixes, yticks=range(lower, 101, 10),
           xlabel="Generated backbones per hotspot",
           ylabel="Mean interface coverage (%)")
    ax.grid(axis="y", color="#E8E8E8", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.legend(loc="lower right", fontsize=9, ncol=2)
    name = {"rfd4": "RFD4", "boltzgen": "BoltzGen"}[rows[0]["model"]]
    title = f"{name} continuous-fragment coverage (RMSD < 2 Å)" if continuous else f"{name} sampling–coverage curve"
    fig.suptitle(title, y=0.96, fontsize=14)
    hotspots = int(rows[0]["planned_samples"]) // int(rows[0]["prefix"])
    fig.savefig(stem.with_suffix(".png"), dpi=300, facecolor="white")
    fig.savefig(stem.with_suffix(".svg"), facecolor="white")
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white")
    plt.close(fig)
    print(f"Saved {stem}; {rows[0]['included_complexes']} targets, {hotspots} hotspots.")


def main(cohort=None, model="rfd4", *, config_path):
    config = read_config(config_path)
    root = Path(config["output_dir"])
    settings = common.read_run_settings(root)
    final = Path(settings["final_dir"])
    prefixes = analysis.analysis_prefixes({**settings, "prefixes": [10, 20, 30, 50, 75, 100]})
    thresholds = [2.5, 2.0, 1.5, 1.0]
    seed = int(settings.get("seed", 42))
    lengths = tuple(range(1, min(5, common.get_peptide_length(settings)) + 1))
    resamples = coverage_rows(root, common.analysis_root(root), prefixes, thresholds, cohort, min_run_lengths=lengths,
                             seeds=tuple(range(seed, seed + 5)), model=model)
    assert len(resamples) == len(prefixes) * len(thresholds) * len(lengths) * 5
    assert len({(row["included_complexes"], row["interface_residues"]) for row in resamples}) == 1
    captured = common.timestamp()
    for row in resamples:
        row["captured_at"] = captured
    rows = summarize_resamples(resamples)
    destination = final / "figures"
    destination.mkdir(exist_ok=True)
    save_plot([row for row in rows if row["min_run_length"] == 1],
              [row for row in resamples if row["min_run_length"] == 1], destination / f"{model}_sampling_coverage")
    save_plot([row for row in rows if row["threshold_A"] == 2.0 and row["min_run_length"] > 1],
              [row for row in resamples if row["threshold_A"] == 2.0 and row["min_run_length"] > 1],
              destination / f"{model}_sampling_continuous_coverage_2A", continuous=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=("rfd4", "boltzgen"), default="rfd4")
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args()
    main(model=args.model, config_path=args.config)
