"""Refresh full-cohort unfiltered per-residue model comparisons."""

import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "scripts/final_analysis"))
from plot_benchmark_comparisons import COLORS, validate_pair
from plot_final_coverage import PREFIXES, THRESHOLDS, analyze_model, load_bundle, write_csv


def draw(rows, dataset, stage, work):
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "font.size": 11,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": .8, "legend.frameon": False,
                         "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig, ax = plt.subplots(figsize=(7.2, 5.0))
    fig.subplots_adjust(left=.13, right=.97, bottom=.15, top=.79)
    for label, color, marker in zip(("RFD", "RFD4_k16", "BoltzGen"), COLORS["models"], ("o", "^", "s")):
        values = [row for row in rows if row["Model"] == label]
        assert [row["Samples"] for row in values] == list(PREFIXES)
        mean = np.asarray([row["Mean_pct"] for row in values])
        sd = np.asarray([row["SD_pct"] for row in values])
        assert np.all(np.diff(mean) >= -1e-10) and sd[-1] == 0
        ax.fill_between(PREFIXES, mean - sd, mean + sd, color=color, alpha=.14, linewidth=0)
        ax.plot(PREFIXES, mean, color=color, marker=marker, markersize=5, linewidth=1.9, label=label)
    ax.set(xlim=(5, 105), ylim=(40, 102), xticks=PREFIXES, yticks=range(40, 101, 10),
           xlabel="Generated backbones per hotspot", ylabel="Mean interface coverage (%)")
    ax.grid(axis="y", color="#E8E8E8", linewidth=.6)
    ax.set_axisbelow(True)
    fig.suptitle(f"{dataset.capitalize()} peptides: 5mer (RMSD < 1.5 Å)", y=.97, fontsize=14)
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.55, .91),
               ncol=3, fontsize=10, columnspacing=1.3, handlelength=1.8)
    try:
        from audit_panel_alignment import require_matplotlib_panel_alignment
    except ImportError:
        pass
    else:
        require_matplotlib_panel_alignment(fig, json_out=work / f"{dataset}.alignment.json", strict=True)
    fig.savefig(stage / f"{dataset}_unfiltered.png", dpi=300, facecolor="white")
    fig.savefig(stage / f"{dataset}_unfiltered.pdf", facecolor="white")
    fig.savefig(stage / f"{dataset}_unfiltered.svg", facecolor="white")
    plt.close(fig)


REPO_ROOT = HERE.parents[3]


def _guard_final_publish(destination: Path, allow_final_publish: bool) -> None:
    final_root = (REPO_ROOT / "final").resolve()
    resolved = destination.expanduser().resolve()
    if (resolved == final_root or resolved.is_relative_to(final_root)) and not (
        allow_final_publish or os.environ.get("FRAGSTITCH_ALLOW_FINAL_PUBLISH") == "1"
    ):
        raise PermissionError(
            f"Refusing to publish inside repo final/ ({resolved}) without explicit "
            "--allow-final-publish or FRAGSTITCH_ALLOW_FINAL_PUBLISH=1"
        )


def main(output_dir=None, work_dir=None, allow_final_publish=False):
    config = yaml.safe_load((HERE / "config.yaml").read_text())
    destination = (
        Path(output_dir).expanduser().resolve()
        if output_dir is not None
        else (HERE / config["output_dir"]).resolve()
    )
    _guard_final_publish(destination, allow_final_publish)
    if work_dir is not None:
        work = Path(work_dir).expanduser().resolve()
    elif output_dir is not None:
        work = destination / "_work"
    else:
        work = (HERE / config["work_dir"]).resolve() / "unfiltered"
    stage = work / "figures"
    stage.mkdir(parents=True, exist_ok=True)
    for dataset, arms in config["datasets"].items():
        paths = [(HERE / arm["input"]).resolve() for arm in arms]
        assert all(path.name.endswith("_filtered") for path in paths)
        paths = [path.with_name(path.name.removesuffix("_filtered")) for path in paths]
        pools = [{p.parent.name: p for p in path.glob("*/complete_rmsd.npz")} for path in paths]
        expected = 67 if dataset == "linear" else 24
        targets = sorted(pools[0])
        assert len(targets) == expected and all(set(pool) == set(targets) for pool in pools)
        for target in targets:
            bundles = [load_bundle(pool[target]) for pool in pools]
            for arm, bundle in zip(arms, bundles):
                meta = bundle["metadata"]
                assert meta["complete_budget"] and "geometry_filter" not in meta
                assert meta["model"] == arm["model"] and meta["generated_length"] == 5
                assert meta["settings"]["seed"] == 42 and not np.any(bundle["status"] == "missing")
                if arm["model"] == "rfd4":
                    assert meta["settings"]["rfd4"].get("bb_ca_tsr_k", 16) == 16
            for bundle in bundles[1:]:
                validate_pair(bundles[0], bundle)
        rows, repetitions, metadata = [], [], {}
        for arm, path in zip(arms, paths):
            mean, sd, resamples, meta = analyze_model(path, arm["model"], targets=targets)
            ti = THRESHOLDS.index(1.5)
            with (path / "coverage.csv").open(newline="") as handle:
                endpoint = np.mean([float(row["Coverage_1p5A_pct"]) for row in csv.DictReader(handle)])
            assert np.isclose(mean[0, -1, ti], endpoint, rtol=0, atol=1e-6)
            for pi, samples in enumerate(PREFIXES):
                rows.append(dict(Model=arm["label"], Samples=samples, RMSD_A=1.5,
                                 Mean_pct=mean[0, pi, ti], SD_pct=sd[0, pi, ti],
                                 Targets=meta["targets"], Hotspots=meta["hotspots"],
                                 Interface_residues=meta["interface_residues"]))
            repetitions.extend(dict(row, Model=arm["label"]) for row in resamples
                               if row["Length"] == 1 and row["RMSD_A"] == 1.5)
            metadata[arm["label"]] = meta
            print(dataset, arm["label"], "targets", meta["targets"], "endpoint", mean[0, -1, ti], flush=True)
        assert len(rows) == 18 and len(repetitions) == 90
        write_csv(stage / f"{dataset}_unfiltered.csv", rows)
        write_csv(work / f"{dataset}_resamples.csv", repetitions)
        (work / f"{dataset}_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
        draw(rows, dataset, stage, work)
    destination.mkdir(parents=True, exist_ok=True)
    for dataset in config["datasets"]:
        for extension in ("png", "pdf", "csv"):
            shutil.copy2(stage / f"{dataset}_unfiltered.{extension}", destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=None, help="Override output directory (defaults to config.yaml)")
    parser.add_argument("--work-dir", type=Path, default=None, help="Override work directory (defaults to <output-dir>/_work when --output-dir is set)")
    parser.add_argument("--allow-final-publish", action="store_true", help="Explicitly authorize writing inside repo final/")
    args = parser.parse_args()
    main(output_dir=args.output_dir, work_dir=args.work_dir, allow_final_publish=args.allow_final_publish)
