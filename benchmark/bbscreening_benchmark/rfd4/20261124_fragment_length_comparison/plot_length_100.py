"""Plot 100-backbone-per-hotspot RFD4 k16 coverage versus fragment length."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
DEFAULT_FINAL_DIR = (
    HERE.parents[4]
    / "final/rfdscreening/bbscreening_benchmark/rfd4/20261124_fragment_length_comparison"
)

FRAG_LENGTHS = tuple(range(3, 11))
WINDOW_SPECS = (
    (1, 1.5, "Per-residue (< 1.5 \u00c5)", "Per-residue RMSD < 1.5 \u00c5", "#236192", "o", "--"),
    (2, 2.5, "2-residue (< 2.5 \u00c5)", "2-residue window RMSD < 2.5 \u00c5", "#528779", "^", "-"),
    (3, 2.5, "3-residue (< 2.5 \u00c5)", "3-residue window RMSD < 2.5 \u00c5", "#9B743D", "s", "-"),
    (4, 2.5, "4-residue (< 2.5 \u00c5)", "4-residue window RMSD < 2.5 \u00c5", "#8A779F", "D", "-"),
    (5, 2.5, "5-residue (< 2.5 \u00c5)", "5-residue window RMSD < 2.5 \u00c5", "#B66A5D", "v", "-"),
)
DATASET_META = {
    "linear": {"label": "Linear peptides", "n_targets": 67, "color": "#236192"},
    "cyclic": {"label": "Cyclic peptides", "n_targets": 24, "color": "#9B743D"},
}


def apply_style() -> None:
    """Apply the benchmark publication matplotlib rcParams."""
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


def parse_fragment_length(model_label: str) -> int:
    """Extract integer generated fragment length from a label like 'RFD4_8mer'."""
    prefix = "RFD4_"
    suffix = "mer"
    if not (model_label.startswith(prefix) and model_label.endswith(suffix)):
        raise ValueError(f"Unexpected model label: {model_label}")
    return int(model_label[len(prefix) : -len(suffix)])


def load_samples100(csv_path: Path) -> list[dict]:
    """Read geometry-filtered coverage rows for Samples == 100."""
    rows: list[dict] = []
    with csv_path.open(newline="", encoding="utf-8") as handle:
        for raw in csv.DictReader(handle):
            if int(raw["Samples"]) != 100:
                continue
            frag_len = parse_fragment_length(raw["Model"])
            rows.append(
                {
                    "Fragment_length": frag_len,
                    "Model": raw["Model"],
                    "Window_length": int(raw["Length"]),
                    "Samples": 100,
                    "RMSD_A": float(raw["RMSD_A"]),
                    "Mean_pct": float(raw["Mean_pct"]),
                    "SD_pct": float(raw["SD_pct"]),
                }
            )
    rows.sort(key=lambda r: (r["Window_length"], r["Fragment_length"]))
    if not rows:
        raise ValueError(f"No Samples==100 rows found in {csv_path}")
    return rows


def write_summary_csv(path: Path, rows: list[dict]) -> None:
    """Write tidy 100-sample summary CSV."""
    fieldnames = [
        "Fragment_length",
        "Model",
        "Window_length",
        "Samples",
        "RMSD_A",
        "Mean_pct",
        "SD_pct",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def series_for_window(rows: list[dict], window_len: int) -> tuple[np.ndarray, np.ndarray]:
    """Return sorted fragment lengths and coverage percentages for one window size."""
    subset = [r for r in rows if r["Window_length"] == window_len]
    xs = np.asarray([r["Fragment_length"] for r in subset], dtype=int)
    ys = np.asarray([r["Mean_pct"] for r in subset], dtype=float)
    return xs, ys


def save_fig(fig: plt.Figure, out_dir: Path, stem: str) -> None:
    """Save figure as 300-DPI PNG and editable SVG."""
    fig.savefig(out_dir / f"{stem}.png", dpi=300, facecolor="white")
    fig.savefig(out_dir / f"{stem}.svg", facecolor="white")
    plt.close(fig)


def draw_single_panel(dataset: str, rows: list[dict], out_dir: Path, ymin: float = 40.0) -> None:
    """Draw a single-panel 5-curve figure (per-residue + 2-5 residue windows)."""
    apply_style()
    meta = DATASET_META[dataset]
    fig, ax = plt.subplots(figsize=(7.6, 5.1))
    fig.subplots_adjust(left=0.12, right=0.97, bottom=0.14, top=0.77)

    for wlen, _rmsd, short_label, _panel_t, color, marker, linestyle in WINDOW_SPECS:
        xs, ys = series_for_window(rows, wlen)
        ax.plot(
            xs,
            ys,
            color=color,
            marker=marker,
            linestyle=linestyle,
            markersize=5.2,
            linewidth=1.9,
            label=short_label,
        )

    ax.set(
        xlim=(2.5, 10.5),
        ylim=(ymin, 102),
        xticks=FRAG_LENGTHS,
        yticks=range(int(ymin), 101, 10),
        xlabel="Generated fragment length (residues)",
        ylabel="Mean interface coverage (%)",
    )
    ax.grid(axis="y", color="#E8E8E8", linewidth=0.6)
    ax.set_axisbelow(True)

    fig.suptitle(
        f"RFD4 fragment length (100 backbones/hotspot): {dataset} (k16, n = {meta['n_targets']})",
        y=0.965,
        fontsize=13,
    )
    handles, labels = ax.get_legend_handles_labels()
    # Reorder for row-major reading with ncol=3: row1=(0,1,2), row2=(3,4)
    order = [0, 3, 1, 4, 2]
    fig.legend(
        [handles[i] for i in order],
        [labels[i] for i in order],
        loc="upper center",
        bbox_to_anchor=(0.545, 0.905),
        ncol=3,
        fontsize=9.8,
        columnspacing=1.2,
        handlelength=2.1,
    )
    save_fig(fig, out_dir, f"{dataset}_100")


def draw_combined_two_panel(
    linear_rows: list[dict],
    cyclic_rows: list[dict],
    out_dir: Path,
    ymin: float = 40.0,
) -> None:
    """Draw side-by-side linear and cyclic 5-curve panels at 100 backbones/hotspot."""
    apply_style()
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 5.2), sharey=True)
    fig.subplots_adjust(left=0.075, right=0.985, bottom=0.145, top=0.755, wspace=0.12)

    panels = (
        ("a", "linear", linear_rows),
        ("b", "cyclic", cyclic_rows),
    )
    for ax, (tag, dataset, rows) in zip(axes, panels):
        meta = DATASET_META[dataset]
        for wlen, _rmsd, short_label, _panel_t, color, marker, linestyle in WINDOW_SPECS:
            xs, ys = series_for_window(rows, wlen)
            ax.plot(
                xs,
                ys,
                color=color,
                marker=marker,
                linestyle=linestyle,
                markersize=5.0,
                linewidth=1.9,
                label=short_label,
            )
        ax.set(
            xlim=(2.5, 10.5),
            ylim=(ymin, 102),
            xticks=FRAG_LENGTHS,
            yticks=range(int(ymin), 101, 10),
        )
        ax.set_title(f"{meta['label']} (n = {meta['n_targets']})", fontsize=11.5, pad=10)
        ax.grid(axis="y", color="#E8E8E8", linewidth=0.6)
        ax.set_axisbelow(True)
        box = ax.get_position()
        fig.text(box.x0 - 0.025, box.y1 + 0.018, tag, fontsize=11.5, fontweight="bold")

    axes[0].set_ylabel("Mean interface coverage (%)", fontsize=11)
    fig.supxlabel("Generated fragment length (residues)", y=0.03, fontsize=11)
    fig.suptitle(
        "RFD4 fragment length at 100 backbones per hotspot (k16, geometry-filtered)",
        y=0.965,
        fontsize=13,
    )
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.53, 0.90),
        ncol=5,
        fontsize=9.8,
        columnspacing=1.1,
        handlelength=2.1,
    )
    save_fig(fig, out_dir, "combined_100")


def draw_five_panel(dataset: str, rows: list[dict], out_dir: Path, ymin: float = 40.0) -> None:
    """Draw the original a-e 5-panel layout with fragment length on the x-axis."""
    apply_style()
    meta = DATASET_META[dataset]
    color = meta["color"]

    fig = plt.figure(figsize=(15.5, 6.5))
    grid = fig.add_gridspec(2, 3, left=0.075, right=0.985, bottom=0.135, top=0.84, wspace=0.24, hspace=0.52)
    axes = [
        fig.add_subplot(grid[:, 0]),
        *[fig.add_subplot(grid[r, c]) for r in (0, 1) for c in (1, 2)],
    ]

    for idx, (ax, (wlen, _rmsd, _short, panel_title, _c, marker, _ls)) in enumerate(zip(axes, WINDOW_SPECS)):
        xs, ys = series_for_window(rows, wlen)
        ax.plot(xs, ys, color=color, marker=marker, markersize=5.2, linewidth=1.9)
        for x, y in zip(xs, ys):
            ax.annotate(
                f"{y:.1f}",
                (x, y),
                textcoords="offset points",
                xytext=(0, 7),
                ha="center",
                va="bottom",
                fontsize=8.5,
                color="#333333",
            )
        ax.set_title(panel_title, fontsize=11, pad=10)
        ytick_step = 10 if idx == 0 else 20
        ymax = 104 if idx == 0 else 109
        ax.set(
            xlim=(2.4, 10.6),
            ylim=(ymin, ymax),
            xticks=FRAG_LENGTHS,
            yticks=range(int(ymin), 101, ytick_step),
        )
        ax.grid(axis="y", color="#E8E8E8", linewidth=0.6)
        ax.set_axisbelow(True)
        box = ax.get_position()
        fig.text(box.x0 - 0.028, box.y1 + 0.017, "abcde"[idx], fontsize=11, fontweight="bold")

    fig.suptitle(
        f"RFD4 fragment length (100 backbones/hotspot): {dataset} (k16, n = {meta['n_targets']})",
        y=0.96,
        fontsize=13,
    )
    fig.supxlabel("Generated fragment length (residues)", y=0.025, fontsize=11)
    fig.supylabel("Mean interface coverage (%)", x=0.018, fontsize=11)
    save_fig(fig, out_dir, f"{dataset}_100_panels")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--final-dir", type=Path, default=DEFAULT_FINAL_DIR)
    parser.add_argument("--ymin", type=float, default=40.0)
    args = parser.parse_args()

    out_dir = args.final_dir.resolve()
    linear_rows = load_samples100(out_dir / "linear.csv")
    cyclic_rows = load_samples100(out_dir / "cyclic.csv")

    write_summary_csv(out_dir / "linear_100.csv", linear_rows)
    write_summary_csv(out_dir / "cyclic_100.csv", cyclic_rows)

    draw_single_panel("linear", linear_rows, out_dir, ymin=args.ymin)
    draw_single_panel("cyclic", cyclic_rows, out_dir, ymin=args.ymin)
    draw_combined_two_panel(linear_rows, cyclic_rows, out_dir, ymin=args.ymin)
    draw_five_panel("linear", linear_rows, out_dir, ymin=args.ymin)
    draw_five_panel("cyclic", cyclic_rows, out_dir, ymin=args.ymin)
    print(f"Exported 100-sample length comparison figures to {out_dir}")


if __name__ == "__main__":
    main()
