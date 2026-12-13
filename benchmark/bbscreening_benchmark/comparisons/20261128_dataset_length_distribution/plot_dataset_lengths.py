"""Plot observed native peptide length distribution for linear and cyclic benchmark cohorts."""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[3]
DEFAULT_LINEAR_CSV = (
    REPO_ROOT
    / "runs/bbscreening_benchmark/shared/20261116_linear_dataset/results/dataset_selection/selected_complexes.csv"
)
DEFAULT_CYCLIC_CSV = (
    REPO_ROOT
    / "runs/bbscreening_benchmark/comparisons/20261117_cyclic_benchmark_history/results/preparation/selection.csv"
)
DEFAULT_OUT_DIR = (
    REPO_ROOT
    / "final/bbscreening_benchmark/comparisons/20261128_dataset_length_distribution"
)

COLORS = {"linear": "#236192", "cyclic": "#9B743D"}


def read_lengths(csv_path: Path, column: str = "peptide_length") -> Counter[int]:
    """Count observed peptide lengths from a selection CSV."""
    counts: Counter[int] = Counter()
    with csv_path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            counts[int(row[column])] += 1
    if not counts:
        raise ValueError(f"No rows loaded from {csv_path}")
    return counts


def write_counts_csv(path: Path, lengths: list[int], linear: Counter[int], cyclic: Counter[int]) -> None:
    """Save exact length distribution counts table."""
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["Observed_peptide_length_aa", "Linear_targets", "Cyclic_targets"],
        )
        writer.writeheader()
        for length in lengths:
            writer.writerow(
                {
                    "Observed_peptide_length_aa": length,
                    "Linear_targets": linear.get(length, 0),
                    "Cyclic_targets": cyclic.get(length, 0),
                }
            )


def draw(lengths: list[int], linear: Counter[int], cyclic: Counter[int], out_dir: Path) -> None:
    """Render grouped bar chart in the benchmark publication matplotlib style."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans"],
            "font.size": 11,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.8,
            "legend.frameon": False,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
        }
    )

    x = np.asarray(lengths, dtype=float)
    lin_vals = np.asarray([linear.get(v, 0) for v in lengths], dtype=int)
    cyc_vals = np.asarray([cyclic.get(v, 0) for v in lengths], dtype=int)
    n_lin, n_cyc = int(lin_vals.sum()), int(cyc_vals.sum())

    fig, ax = plt.subplots(figsize=(8.6, 4.4))
    fig.subplots_adjust(left=0.09, right=0.98, bottom=0.16, top=0.77)

    width = 0.37
    bars_lin = ax.bar(
        x - width / 2 - 0.02,
        lin_vals,
        width=width,
        color=COLORS["linear"],
        label=f"Linear peptides (n = {n_lin})",
    )
    bars_cyc = ax.bar(
        x + width / 2 + 0.02,
        cyc_vals,
        width=width,
        color=COLORS["cyclic"],
        label=f"Cyclic peptides (n = {n_cyc})",
    )

    for bars in (bars_lin, bars_cyc):
        labels = [str(int(bar.get_height())) if bar.get_height() > 0 else "" for bar in bars]
        ax.bar_label(bars, labels=labels, padding=2.5, fontsize=9, color="#222222")

    ymax = max(int(lin_vals.max()), int(cyc_vals.max()))
    ax.set(
        xlim=(min(lengths) - 0.75, max(lengths) + 0.75),
        ylim=(0, ymax + 1.15),
        xticks=lengths,
        yticks=range(0, ymax + 1, 2),
        xlabel="Observed native peptide length (aa)",
        ylabel="Number of targets",
    )
    ax.grid(axis="y", color="#E8E8E8", linewidth=0.6)
    ax.set_axisbelow(True)

    fig.suptitle("Benchmark datasets: native peptide length distribution", y=0.96, fontsize=14)
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.535, 0.89),
        ncol=2,
        fontsize=10.5,
        columnspacing=1.8,
        handlelength=1.4,
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / "dataset_native_peptide_length.png", dpi=300, facecolor="white")
    fig.savefig(out_dir / "dataset_native_peptide_length.svg", facecolor="white")
    plt.close(fig)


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


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--linear-csv", type=Path, default=DEFAULT_LINEAR_CSV)
    parser.add_argument("--cyclic-csv", type=Path, default=DEFAULT_CYCLIC_CSV)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--allow-final-publish", action="store_true", help="Explicitly authorize writing inside repo final/")
    args = parser.parse_args()

    out_dir = args.output_dir.expanduser().resolve()
    _guard_final_publish(out_dir, args.allow_final_publish)

    linear = read_lengths(args.linear_csv)
    cyclic = read_lengths(args.cyclic_csv)
    lengths = list(range(min(*linear, *cyclic), max(*linear, *cyclic) + 1))

    out_dir.mkdir(parents=True, exist_ok=True)
    write_counts_csv(out_dir / "dataset_native_peptide_length.csv", lengths, linear, cyclic)
    draw(lengths, linear, cyclic, out_dir)
    print(f"Exported dataset length distribution (linear={sum(linear.values())}, cyclic={sum(cyclic.values())}) to {out_dir}")


if __name__ == "__main__":
    main()
