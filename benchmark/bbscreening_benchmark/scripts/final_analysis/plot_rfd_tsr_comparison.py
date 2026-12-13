"""Compare RFD and RFD4 backbone TSR k16/k1 on shared complete 5mer targets."""

import argparse
import json
from pathlib import Path

import numpy as np

from plot_final_coverage import (
    PREFIXES, THRESHOLDS, WINDOW_KEYS, analyze_model, load_bundle, overlay_bundle, retained_indices, write_csv,
)


LABELS = ("RFD", "RFD4_bb_ca_tsr_k16", "RFD4_bb_ca_tsr_k1")
COLORS = ("#236192", "#9B743D", "#528779")


def paired_targets(rfd, rfd4, rfd4_k16, rfd4_k16_updates):
    paths = [{p.parent.name: p for p in folder.glob("*/complete_rmsd.npz")}
             for folder in (rfd, rfd4_k16, rfd4)]
    updates = {p.parent.name: p for p in rfd4_k16_updates.glob("*/complete_rmsd.npz")}
    if not set(updates) <= set(paths[1]):
        raise ValueError("Updated k16 targets are outside the original cohort")
    shared = sorted(set(paths[0]) & set(paths[1]) & set(paths[2]))
    if not shared:
        raise ValueError("No shared completed targets")
    for cid in shared:
        bundles = [load_bundle(pool[cid]) for pool in paths]
        metadata = [b["metadata"] for b in bundles]
        rows = [{r["hotspot_id"]: r for r in meta["task_rows"]} for meta in metadata]
        if cid in updates:
            changed = load_bundle(updates[cid])
            overlay_bundle(bundles[1], changed)
            rows[1].update({r["hotspot_id"]: r for r in changed["metadata"]["task_rows"]})
        if tuple(meta["model"] for meta in metadata) != ("rfd", "rfd4", "rfd4"):
            raise ValueError(f"Expected RFD and RFD4 inputs: {cid}")
        if any(meta["generated_length"] != 5 for meta in metadata):
            raise ValueError(f"Expected fixed 5mer generation: {cid}")
        if any(meta["settings"]["seed"] != 42 for meta in metadata):
            raise ValueError(f"Expected seed 42 in the historical three-condition comparison: {cid}")
        if (metadata[1]["settings"]["rfd4"].get("bb_ca_tsr_k", 16) != 16
                or metadata[2]["settings"]["rfd4"].get("bb_ca_tsr_k") != 1):
            raise ValueError(f"Expected RFD4 backbone TSR k16 and k1: {cid}")
        for index in (1, 2):
            for key in (*WINDOW_KEYS, "hotspot_id"):
                if not np.array_equal(bundles[0][key], bundles[index][key]):
                    raise ValueError(f"Paired sample/reference membership differs: {cid}: {key}")
            for key in ("complex_id", "native_records", "peptide_edges"):
                if metadata[0][key] != metadata[index][key]:
                    raise ValueError(f"Paired native reference differs: {cid}: {key}")
            for key in ("reference_type", "native_interface_cutoff_A", "hotspot_distance_max_A"):
                if metadata[0]["settings"].get(key) != metadata[index]["settings"].get(key):
                    raise ValueError(f"Paired reference settings differ: {cid}: {key}")
            for hotspot, row in rows[index].items():
                reference = rows[0][hotspot]
                if (reference["receptor_sequence"] != row["receptor_sequence"]
                        or retained_indices(reference) != retained_indices(row)
                        or json.loads(reference.get("segments_json") or "[]") != json.loads(row.get("segments_json") or "[]")):
                    raise ValueError(f"Paired receptor selection differs: {cid}: {hotspot}")
        for hotspot in rows[1]:
            if rows[1][hotspot]["hotspot_atoms"] != rows[2][hotspot]["hotspot_atoms"]:
                raise ValueError(f"RFD4 hotspot atoms differ between k16 and k1: {cid}: {hotspot}")
    excluded = {label: sorted(set(pool) - set(shared)) for label, pool in zip(LABELS, paths)}
    return shared, excluded


def draw(results, destination, work_dir, *, labels=LABELS, colors=COLORS, title=None,
         stem="rfd_vs_rfd4_tsr_k1", sample_points=None, markers=("o", "^", "s", "D", "v", "P", "X", "*"),
         window_ymin=0):
    points = PREFIXES if sample_points is None else sample_points
    ticks = points
    xmax = max(points) * 1.07
    if not 1 <= len(results) <= len(markers) or len(labels) != len(results) or len(colors) != len(results):
        raise ValueError(f"Expected one to {len(markers)} results with matching labels and colors")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": .8, "legend.frameon": False, "pdf.fonttype": 42})
    fig = plt.figure(figsize=(18.5 if len(points) > 6 else 15.5, 6.5))
    grid = fig.add_gridspec(2, 3, left=.075, right=.985, bottom=.15, top=.81, wspace=.25, hspace=.55)
    axes = [fig.add_subplot(grid[:, 0]), *[fig.add_subplot(grid[r, c]) for r in (0, 1) for c in (1, 2)]]
    table = []
    for length, ax in enumerate(axes, 1):
        threshold = 1.5 if length == 1 else 2.5
        ti = THRESHOLDS.index(threshold)
        for label, color, marker, (mean, sd, _, metadata) in zip(labels, colors, markers, results):
            if length not in metadata["lengths"]:
                continue
            li = metadata["lengths"].index(length)
            values, spread = mean[li, :, ti], sd[li, :, ti]
            ax.fill_between(points, values - spread, values + spread, color=color, alpha=.16, linewidth=0)
            ax.plot(points, values, color=color, marker=marker, markersize=4.5, linewidth=1.8, label=label)
            table.extend({"Model": label, "Length": length, "Samples": sample, "RMSD_A": threshold,
                          "Mean_pct": value, "SD_pct": error}
                         for sample, value, error in zip(points, values, spread))
        panel_title = "Per-residue RMSD < 1.5 Å" if length == 1 else f"{length}-residue window RMSD < 2.5 Å"
        ax.set_title(panel_title, fontsize=11, pad=10)
        ymin = 0 if length == 1 else window_ymin
        ax.set(xlim=(0, xmax), ylim=(ymin, 104), xticks=ticks, yticks=range(ymin, 101, 20))
        ax.grid(axis="y", color="#E8E8E8", linewidth=.6)
        ax.set_axisbelow(True)
        box = ax.get_position()
        fig.text(box.x0 - .028, box.y1 + .017, "abcde"[length - 1], fontsize=11, fontweight="bold")
    reference = results[0][3]["reference"]
    fig.suptitle(title if title is not None else f"RFD vs RFD4 (bb_ca TSR k16/k1): {reference} 5mer",
                 y=.975, fontsize=11)
    handles, legend_labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc="upper center", bbox_to_anchor=(.5, .93), ncol=len(labels), fontsize=11)
    fig.supxlabel("Generated backbones per hotspot", y=.025, fontsize=11)
    fig.supylabel("Mean interface coverage (%)", x=.018, fontsize=11)
    fig.canvas.draw()
    try:
        from audit_panel_alignment import require_matplotlib_panel_alignment
    except ImportError:
        require_matplotlib_panel_alignment = None
    if require_matplotlib_panel_alignment is not None:
        require_matplotlib_panel_alignment(fig, json_out=work_dir / "comparison.alignment.json", strict=True)
    for extension in ("png", "pdf"):
        fig.savefig(destination / f"{stem}.{extension}", dpi=300, facecolor="white")
    plt.close(fig)
    write_csv(destination / f"{stem}.csv", table)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rfd", type=Path, required=True)
    parser.add_argument("--rfd4", type=Path, required=True)
    parser.add_argument("--rfd4-k16", type=Path, required=True)
    parser.add_argument("--rfd4-k16-updates", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    args = parser.parse_args()
    shared, excluded = paired_targets(args.rfd, args.rfd4, args.rfd4_k16, args.rfd4_k16_updates)
    results = [analyze_model(args.rfd, "rfd", targets=shared),
               analyze_model(args.rfd4_k16_updates, "rfd4", baseline=args.rfd4_k16, targets=shared),
               analyze_model(args.rfd4, "rfd4", targets=shared)]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.work_dir.mkdir(parents=True, exist_ok=True)
    for label, (_, _, rows, _) in zip(LABELS, results):
        selected = [dict(row, Model=label) for row in rows
                    if row["RMSD_A"] == (1.5 if row["Length"] == 1 else 2.5)]
        write_csv(args.work_dir / f"{label}_resamples.csv", selected)
    metadata = {"common_targets": shared, "excluded_targets": excluded,
                "methods": {label: result[3] for label, result in zip(LABELS, results)}}
    (args.work_dir / "comparison_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    draw(results, args.output_dir, args.work_dir)
    print(f"Saved paired comparison: {len(shared)} targets, {results[0][3]['hotspots']} hotspots per model")


if __name__ == "__main__":
    main()
