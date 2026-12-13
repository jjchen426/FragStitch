"""Compare complete paired RFD4 pools after fitting the same retained receptor atoms."""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "benchmark_model"))
import benchmark_common as common
import analysis

THRESHOLDS = (2.5, 2.0, 1.5, 1.0)


def sequence(residues):
    return "".join(common.STANDARD_AA3_TO_AA1[r.name] for r in residues)


def collect_pairs(root, final):
    sites = common.group_hotspots(common.model_mapping(root, "rfd4"), run_root=root)
    jobs, inventory = [], []
    for cid, rows in sorted(sites.items()):
        if rows[0]["receptor_length"] == rows[0]["source_receptor_length"]:
            continue
        hotspots = {r["hotspot_id"] for r in rows}
        record = {"complex_id": cid, "hotspots": len(hotspots),
                  "full_length_aa": int(rows[0]["source_receptor_length"]),
                  "cropped_aa": int(rows[0]["receptor_length"])}
        pools, tasks = {}, {}
        included = True
        full_run = root.parent / "20261116_linear_5mer_full_length"
        for condition, run, result in (("full_length", full_run, common.analysis_root(full_run)),
                                      ("cropped", root, final)):
            path = result / cid / "samples.csv"
            samples = ([r for r in common.read_csv(path) if r["hotspot_id"] in hotspots]
                       if path.exists() else [])
            keys = {(r["hotspot_id"], int(r["sample_index"])) for r in samples}
            assert len(keys) == len(samples), (cid, condition, "duplicate sample slots")
            present = Counter(r["hotspot_id"] for r in samples if r["status"] != "missing")
            missing_paths = sum(not Path(r["generated_path"]).is_file()
                                for r in samples if r["status"] != "missing")
            complete = (keys == {(h, i) for h in hotspots for i in range(100)}
                        and all(present[h] == 100 for h in hotspots) and not missing_paths)
            record.update({f"{condition}_outputs": sum(present.values()),
                           f"{condition}_complete_hotspots": sum(present[h] == 100 for h in hotspots),
                           f"{condition}_missing_paths": missing_paths})
            included &= complete
            pools[condition] = samples
            task_path = run / "_work/rfd4" / cid / f"{rows[0]['hotspot_id']}.task.yaml"
            if complete:
                tasks[condition] = yaml.safe_load(task_path.read_text())
        record.update(included=included,
                      reason="paired_complete_budget" if included else "incomplete_full_length_control")
        inventory.append(record)
        if included:
            jobs.append({"record": record, "pools": pools, "tasks": tasks,
                         "published_coverage": str(final / "rfd4" / cid / "coverage.csv")})
    return jobs, inventory


def compare_case(job):
    record, tasks = job["record"], job["tasks"]
    row = tasks["cropped"]["row"]
    reference = common.read_structure(row["pdb_path"])[0]
    receptor = common.backbone_residues(reference[row["receptor_chain"]])
    peptide = common.backbone_residues(reference[row["peptide_chain"]])
    retained = common.retained_indices(row)
    native_receptor, native_peptide = common.backbone(receptor)[retained], common.backbone(peptide)
    native = analysis.native_residue_records(row, receptor, peptide, cutoff=5.0)
    interface = np.array([r["is_interface"] for r in native], dtype=bool)
    assert interface.any()
    assert sequence(receptor) == tasks["full_length"]["row"]["receptor_sequence"]
    assert sequence([receptor[i] for i in retained]) == row["receptor_sequence"]
    settings = {}
    for condition, task in tasks.items():
        settings[condition] = dict(arg.split("=", 1) for arg in task["command"] if "=" in arg)
        record[f"{condition}_batch_size"] = int(settings[condition]["batch_size"])
    for key in ("seed", "num_replicates", "recycle_strategy", "hf_ckpt_path"):
        assert settings["full_length"][key] == settings["cropped"][key], (record["complex_id"], key)
    best, owners = {}, {}
    for condition, samples in job["pools"].items():
        expected = tasks[condition]["row"]["receptor_sequence"]
        mapping_path = tasks[condition]["row"].get("model_residue_mapping")
        mapping = common.read_csv(mapping_path) if mapping_path else []
        best[condition] = np.full(len(peptide), np.inf)
        owners[condition] = [""] * len(peptide)
        valid = 0
        for sample in samples:
            if sample["status"] != "ok":
                continue
            model = common.read_structure(sample["generated_path"])[0]
            chains = [common.backbone_residues(chain) for chain in model]
            chains = [chain for chain in chains if chain]
            sequences = [sequence(chain) for chain in chains]
            assert len(chains) == 2 and sequences.count(expected) == 1, sample["generated_path"]
            rec_index = sequences.index(expected)
            rec, pep = chains[rec_index], chains[1 - rec_index]
            assert len(pep) == 5
            if mapping:
                output = {(chain.name, residue.seqid.num, str(residue.seqid.icode).strip()): residue
                          for chain in model for residue in common.backbone_residues(chain)}
                rec = [output[(r["output_chain"], int(r["output_residue"]), r["output_insertion_code"])]
                       for r in mapping]
                assert sequence(rec) == expected
            generated_receptor = common.backbone(rec)
            if condition == "full_length":
                generated_receptor = generated_receptor[retained]
            aligned, _ = analysis.align_peptide(generated_receptor, native_receptor, common.backbone(pep))
            errors = np.sqrt(np.mean(np.sum((aligned[:, None] - native_peptide[None]) ** 2,
                                           axis=-1), axis=-1)).min(axis=0)
            assert np.isfinite(errors).all()
            for index in np.flatnonzero(errors < best[condition]):
                owners[condition][index] = f"{sample['hotspot_id']}:{sample['sample_index']}"
            best[condition] = np.minimum(best[condition], errors)
            valid += 1
        record[f"{condition}_valid_samples"] = valid
    coverage = []
    published = common.read_csv(job["published_coverage"])
    for threshold in THRESHOLDS:
        full = best["full_length"] < threshold
        crop = best["cropped"] < threshold
        result = {**record, "threshold_A": threshold, "interface_residues": int(interface.sum()),
                  "full_length_covered": int((full & interface).sum()),
                  "cropped_covered": int((crop & interface).sum()),
                  "gained_residues": int((~full & crop & interface).sum()),
                  "lost_residues": int((full & ~crop & interface).sum())}
        for condition in ("full_length", "cropped"):
            result[f"{condition}_coverage_pct"] = 100 * result[f"{condition}_covered"] / result["interface_residues"]
        result["difference_pp"] = result["cropped_coverage_pct"] - result["full_length_coverage_pct"]
        previous = next(r for r in published if int(r["prefix"]) == 100
                        and int(r["min_run_length"]) == 1 and float(r["threshold_A"]) == threshold)
        assert result["cropped_covered"] == int(previous["covered_interface_residues"])
        coverage.append(result)
    residues = [{**residue,
                 **{f"{condition}_best_rmsd_A": best[condition][i] for condition in best},
                 **{f"{condition}_best_sample": owners[condition][i] for condition in best}}
                for i, residue in enumerate(native)]
    print(f"Compared {record['complex_id']}: {record['hotspots']} hotspots per condition", flush=True)
    return coverage, residues


def summarize(rows):
    summaries = []
    for threshold in THRESHOLDS:
        current = [r for r in rows if float(r["threshold_A"]) == threshold]
        full = np.array([float(r["full_length_coverage_pct"]) for r in current])
        crop = np.array([float(r["cropped_coverage_pct"]) for r in current])
        diff = crop - full
        summary = {"threshold_A": threshold, "paired_targets": len(current),
                   "hotspots_per_condition": sum(int(r["hotspots"]) for r in current),
                   "samples_per_condition": 100 * sum(int(r["hotspots"]) for r in current),
                   "interface_residues": sum(int(r["interface_residues"]) for r in current),
                   "full_length_mean_pct": float(full.mean()), "cropped_mean_pct": float(crop.mean()),
                   "mean_difference_pp": float(diff.mean()),
                   "improved_targets": int((diff > 0).sum()), "equal_targets": int((diff == 0).sum()),
                   "decreased_targets": int((diff < 0).sum()),
                   "gained_residues": sum(int(r["gained_residues"]) for r in current),
                   "lost_residues": sum(int(r["lost_residues"]) for r in current)}
        for name, values in (("full_length", full), ("cropped", crop)):
            summary[f"{name}_sem_pct"] = float(values.std(ddof=1) / np.sqrt(len(values)))
        summaries.append(summary)
    return summaries


def plot(rows, stem):
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"],
                         "font.size": 10, "axes.labelsize": 11, "axes.linewidth": 0.8,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    fig.subplots_adjust(left=0.12, right=0.98, bottom=0.16, top=0.82)
    colors = ("#56738D", "#258878")
    for index, threshold in enumerate(THRESHOLDS):
        pairs = sorted((r for r in rows if float(r["threshold_A"]) == threshold), key=lambda r: r["complex_id"])
        values = np.array([[float(r[f"{condition}_coverage_pct"]) for r in pairs]
                           for condition in ("full_length", "cropped")])
        assert np.all((values >= 0) & (values <= 100))
        jitter = np.linspace(-0.09, 0.09, len(pairs))
        centers = np.array([index - 0.19, index + 0.19])
        for target in range(len(pairs)):
            ax.plot(centers + jitter[target], values[:, target], color="#777777",
                    alpha=0.32, linewidth=0.6, zorder=2)
        for group, label in enumerate(("Full-length", "Cropped")):
            mean = values[group].mean()
            sem = values[group].std(ddof=1) / np.sqrt(len(pairs))
            ax.bar(centers[group], mean, width=0.31, color=colors[group], alpha=0.22,
                   edgecolor=colors[group], linewidth=0.9, zorder=1)
            ax.errorbar(centers[group], mean, yerr=sem, capsize=3, color=colors[group],
                        linewidth=1.3, zorder=4)
            ax.scatter(centers[group] + jitter, values[group], s=21, color=colors[group],
                       marker="o" if group == 0 else "s", edgecolors="white", linewidths=0.3,
                       alpha=0.85, zorder=3, label=label if index == 0 else None)
    ax.set(xlim=(-0.62, 3.62), ylim=(0, 105), xticks=range(4),
           xticklabels=[f"{t:g}" for t in THRESHOLDS], yticks=range(0, 101, 20),
           xlabel="Backbone RMSD cutoff (Å)", ylabel="Interface residue coverage (%)")
    ax.grid(axis="y", color="#E8E8E8", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1.025), ncol=2, fontsize=10,
              borderaxespad=0, columnspacing=1.5, handletextpad=0.4)
    fig.suptitle("RFD4: full-length vs cropped", y=0.98, fontsize=14)
    fig.savefig(stem.with_suffix(".png"), dpi=300, facecolor="white")
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white")
    fig.savefig(stem.with_suffix(".svg"), facecolor="white")
    plt.close(fig)


def main():
    root = (HERE.parents[4] / "runs/rfdscreening/bbscreening_benchmark/rfd4/20261116_linear_5mer_old_hotspot_bb_ca_tsr_k16")
    final = common.final_root(root)
    stem = final / "figures/rfd4_crop_comparison"
    stem.parent.mkdir(exist_ok=True)
    jobs, inventory = collect_pairs(root, common.analysis_root(root))
    assert jobs
    common.write_csv(stem.with_name(stem.name + "_cohort.csv"), inventory)
    rows, residues = [], []
    with ProcessPoolExecutor(max_workers=4) as pool:
        for coverage, positions in pool.map(compare_case, jobs):
            rows.extend(coverage)
            residues.extend(positions)
    summary = summarize(rows)
    common.write_csv(stem.with_suffix(".csv"), rows)
    common.write_csv(stem.with_name(stem.name + "_residues.csv"), residues)
    common.write_csv(stem.with_name(stem.name + "_summary.csv"), summary)
    plot(rows, stem)
    print(yaml.safe_dump(summary, sort_keys=False), flush=True)


if __name__ == "__main__":
    main()
