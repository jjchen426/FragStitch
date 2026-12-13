"""Refresh derived reviews after repairing the original 4fii/A32 and 5v3r/A142 pools."""

from collections import defaultdict
from pathlib import Path
import json
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[5]
RUN = ROOT / "runs/rfdscreening/bbscreening_benchmark/comparisons/20261116_linear_benchmark_history"
RFD4_RUN = ROOT / "runs/rfdscreening/bbscreening_benchmark/rfd4/20261116_linear_5mer_old_hotspot_bb_ca_tsr_k16"
CACHE = RUN / "_work/sampling_comparison_20261123"
DIVERSITY = RUN / "_work/within_hotspot_rmsd_20261123"
sys.path[:0] = [str(CACHE), str(DIVERSITY)]
import plot_comparison as sampling
import analyze as diversity

REPAIRS = {"4fii": "A32", "5v3r": "A142"}
KEY = ("linear", "rfd4", 5)
METRICS = ["receptor_frame_mean_A", "peptide_fitted_mean_A"]


def replace_rows(rows, selected, replacements):
    """Keep all unselected records and their relative order unchanged."""
    result, inserted = [], False
    for row in rows:
        if selected(row):
            if not inserted:
                result.extend(replacements)
                inserted = True
        else:
            result.append(row)
    assert inserted and sum(map(selected, rows)) == len(replacements)
    assert [r for r in result if not selected(r)] == [r for r in rows if not selected(r)]
    return result


def selected_condition(row):
    return row["dataset"] == "linear" and row["model"] == "rfd4"


def cache_name(cid):
    return f"linear|rfd4|5|{cid}"


def main():
    sources = sampling.read_csv(CACHE / "sources.csv")
    cohorts = json.loads((CACHE / "cohorts.json").read_text())
    sites = defaultdict(set)
    for row in sampling.read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/inputs/hotspots_mapping.csv"):
        sites[row["complex_id"]].add(row["hotspot_id"])
    with np.load(CACHE / "per_sample_rmsd.npz") as saved:
        arrays = {name: saved[name] for name in saved.files}
    interfaces, permutations = {}, {}
    generators = {seed: np.random.default_rng(seed) for seed in sampling.SEEDS}
    for cid in sorted(sites):
        table = RFD4_RUN / "results/analysis" / cid / "residue_coverage.csv"
        interfaces[cid] = sorted({int(r["native_index"]) for r in sampling.read_csv(table)
                                  if r["is_interface"] == "True"})
        for seed, generator in generators.items():
            permutations["linear", cid, seed] = np.stack([
                generator.permutation(100) for _ in sorted(sites[cid])])

    hotspot_rows = sampling.read_csv(DIVERSITY / "hotspot_rmsd.csv")
    repaired_rows = []
    for cid, hotspot in REPAIRS.items():
        selected = [r for r in sources if selected_condition(r) and r["length"] == "5"
                    and r["complex_id"] == cid and r["hotspot_id"] == hotspot]
        assert len(selected) == 1 and selected[0]["revised"] == "False"
        source = selected[0]
        assert Path(source["source"]) == RFD4_RUN / "results/analysis" / cid / "samples.csv"
        slots = [r for r in sampling.read_csv(Path(source["source"])) if r["hotspot_id"] == hotspot]
        slots.sort(key=lambda r: int(r["sample_index"]))
        assert [int(r["sample_index"]) for r in slots] == list(range(100))
        assert all(r["status"] == "ok" for r in slots)
        pool = {"source": source["source"], "table": source["evidence"],
                "status": [r["status"] for r in slots], "revised": False}
        _, _, errors, valid, raw_count = sampling.calculate_case((KEY, cid, interfaces[cid], {hotspot: pool}))
        assert valid.all() and raw_count == 0
        index = sorted(sites[cid]).index(hotspot)
        updated = arrays[cache_name(cid)].copy()
        updated[index] = errors[0]
        arrays[cache_name(cid)] = updated
        old = [r for r in hotspot_rows if selected_condition(r) and r["complex_id"] == cid
               and r["hotspot_id"] == hotspot]
        assert len(old) == 1
        paired = {(cid, hotspot)} if old[0]["paired_hotspot"] == "True" else set()
        repaired_rows.extend(diversity.measure_target((
            "linear", "rfd4", cid, {hotspot: pool}, paired, old[0]["complete_target"] == "True")))

    with np.load(CACHE / "per_sample_rmsd.npz") as saved:
        assert set(arrays) == set(saved.files)
        for name, value in arrays.items():
            original = saved[name]
            assert value.shape == original.shape
            cid = name.split("|")[-1]
            if name in {cache_name(cid) for cid in REPAIRS}:
                keep = [i for i, h in enumerate(sorted(sites[cid])) if h != REPAIRS[cid]]
                assert np.array_equal(value[keep], original[keep])
            else:
                assert np.array_equal(value, original)

    linear_arrays = {(KEY, cid): arrays[cache_name(cid)] for cid in cohorts["linear"]["lengths"]}
    valid_arrays = {(KEY, cid): np.ones(value.shape[:2], dtype=bool)
                    for (_, cid), value in linear_arrays.items()}
    assert all(int(r["valid_samples"]) == 100 for r in sources
               if selected_condition(r) and r["length"] == "5")
    tables = {name: sampling.read_csv(CACHE / name) for name in
              ["coverage.csv", "resamples.csv", "per_target_resamples.csv.gz"]}
    for comparison in ["models", "lengths"]:
        results = sampling.summarize(KEY, cohorts["linear"][comparison], sites, interfaces,
                                     linear_arrays, valid_arrays, permutations)
        for name, rows in zip(tables, results):
            for row in rows:
                row["comparison"] = comparison
            tables[name] = replace_rows(tables[name], lambda r: selected_condition(r)
                and str(r["length"]) == "5" and r["comparison"] == comparison, rows)

    for repaired in repaired_rows:
        hotspot_rows = replace_rows(hotspot_rows, lambda r: selected_condition(r)
            and r["complex_id"] == repaired["complex_id"]
            and r["hotspot_id"] == repaired["hotspot_id"], [repaired])
    summaries, targets = [], []
    for scope in ["all_completed", "paired_hotspots", "complete_targets"]:
        selected = [r for r in hotspot_rows if selected_condition(r)
                    and (scope == "all_completed" or str(r["paired_hotspot"]) == "True")
                    and (scope != "complete_targets" or str(r["complete_target"]) == "True")]
        groups = defaultdict(list)
        for row in selected:
            groups[row["complex_id"]].append(row)
        means = {cid: {metric: float(np.mean([float(r[metric]) for r in rows])) for metric in METRICS}
                 for cid, rows in groups.items()}
        summary = {"dataset": "linear", "scope": scope, "model": "rfd4", "targets": len(groups),
                   "hotspots": len(selected), "samples": 100 * len(selected), "pairs": 4950 * len(selected)}
        for metric in METRICS:
            summary["hotspot_mean_" + metric] = float(np.mean([float(r[metric]) for r in selected]))
            summary["target_mean_" + metric] = float(np.mean([row[metric] for row in means.values()]))
        summaries.append(summary)
        targets.extend({"dataset": "linear", "scope": scope, "model": "rfd4", "complex_id": cid,
                        "hotspots": len(groups[cid]), **mean} for cid, mean in means.items())
    diversity_tables = {"hotspot_rmsd.csv": hotspot_rows}
    for name, rows in [("summary.csv", summaries), ("target_rmsd.csv", targets)]:
        diversity_tables[name] = replace_rows(sampling.read_csv(DIVERSITY / name), selected_condition, rows)

    temporary = CACHE / "per_sample_rmsd.updated.npz"
    np.savez_compressed(temporary, **arrays)
    temporary.replace(CACHE / "per_sample_rmsd.npz")
    for folder, outputs in [(CACHE, tables), (DIVERSITY, diversity_tables)]:
        for name, rows in outputs.items():
            sampling.common.write_csv(folder / name, rows)
    for comparison in ["models", "lengths"]:
        chart = [dict(r) for r in tables["coverage.csv"]
                 if r["dataset"] == "linear" and r["comparison"] == comparison]
        for row in chart:
            for field in ["length", "prefix"]:
                row[field] = int(row[field])
            for field in ["macro_coverage", "macro_coverage_sd"]:
                row[field] = float(row[field])
        sampling.draw(chart, "linear", comparison)

    readme = CACHE / "README.md"
    lines = readme.read_text().splitlines()
    for row in sampling.read_csv(CACHE / "coverage.csv"):
        if selected_condition(row) and row["length"] == "5" and row["prefix"] == "100":
            prefix = f"| linear | {row['comparison']} | rfd4 | 5 |"
            indices = [i for i, line in enumerate(lines) if line.startswith(prefix)]
            assert len(indices) == 1
            lines[indices[0]] = f"{prefix} {100 * float(row['macro_coverage']):.2f} |"
    readme.write_text("\n".join(lines) + "\n")
    readme = DIVERSITY / "README.md"
    lines = readme.read_text().splitlines()
    summary = next(r for r in sampling.read_csv(DIVERSITY / "summary.csv")
                   if selected_condition(r) and r["scope"] == "paired_hotspots")
    indices = [i for i, line in enumerate(lines) if line.startswith("| linear | rfd4 |")]
    assert len(indices) == 1
    lines[indices[0]] = (f"| linear | rfd4 | {summary['targets']} | {summary['hotspots']} | "
                         f"{float(summary['hotspot_mean_receptor_frame_mean_A']):.5f} | "
                         f"{float(summary['hotspot_mean_peptide_fitted_mean_A']):.5f} |")
    readme.write_text("\n".join(lines) + "\n")
    print("Refreshed 4fii/A32 and 5v3r/A142 derived reviews; preserved unrelated cache arrays and rows.")


if __name__ == "__main__":
    main()
