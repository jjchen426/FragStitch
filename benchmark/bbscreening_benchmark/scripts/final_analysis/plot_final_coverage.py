"""Plot full-cohort interface coverage from the compact whole-window RMSD files."""

import argparse
import csv
import json
import os
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmark_model"))
from table_io import write_csv

import numpy as np


PREFIXES = (10, 20, 30, 50, 75, 100)
THRESHOLDS = (2.5, 2.0, 1.5, 1.0)
SEEDS = (42, 43, 44, 45, 46)
COLORS = ("#236192", "#528779", "#9B743D", "#8A779F")
MARKERS = ("o", "s", "^", "D")
WINDOW_KEYS = ("window_id", "window_length", "native_indices", "interface_count", "sample_index")


def load_bundle(path):
    with np.load(path, allow_pickle=False) as source:
        bundle = {key: source[key] for key in (*WINDOW_KEYS, "rmsd_A", "hotspot_id", "status")}
        bundle["metadata"] = json.loads(str(source["metadata_json"]))
    meta, errors = bundle["metadata"], bundle["rmsd_A"]
    settings = meta["settings"]
    if type(settings.get("seed")) is not int or settings.get("samples_per_hotspot") != 100:
        raise ValueError(f"Expected an integer generation seed and 100 planned samples per hotspot: {path}")
    if type(meta["generated_length"]) is not int or meta["generated_length"] < 2 or settings.get("peptide_length") != meta["generated_length"]:
        raise ValueError(f"Generated length disagrees with the plotting condition: {path}")
    if meta["index_base"] != 0 or meta["atoms"] != ["N", "CA", "C", "O"]:
        raise ValueError(f"Unsupported native coordinate schema: {path}")
    if not np.array_equal(bundle["sample_index"], np.arange(100)):
        raise ValueError(f"Unexpected sample slots: {path}")
    h, w = len(bundle["hotspot_id"]), len(bundle["window_length"])
    if errors.shape != (h, 100, w) or bundle["status"].shape != (h, 100):
        raise ValueError(f"RMSD/status dimensions disagree: {path}")
    if len(set(bundle["hotspot_id"])) != h or len(meta["task_rows"]) != h:
        raise ValueError(f"Duplicate hotspots or incomplete task metadata: {path}")
    if {r["hotspot_id"] for r in meta["task_rows"]} != set(bundle["hotspot_id"]):
        raise ValueError(f"Task metadata disagrees with hotspot membership: {path}")
    if not np.isin(bundle["status"], ("ok", "invalid", "missing")).all():
        raise ValueError(f"Unknown sample status: {path}")
    indices, lengths = bundle["native_indices"], bundle["window_length"]
    count = len(meta["native_records"])
    if indices.shape != (w, min(count, meta["generated_length"])):
        raise ValueError(f"Native window dimensions disagree: {path}")
    if np.any(lengths < 1) or np.any(lengths > indices.shape[1]):
        raise ValueError(f"Unsupported window length: {path}")
    active = np.arange(indices.shape[1])[None, :] < lengths[:, None]
    if np.any(indices[active] < 0) or np.any(indices[active] >= count) or np.any(indices[~active] != -1):
        raise ValueError(f"Native window indices/padding disagree: {path}")
    interface = np.asarray([r["is_interface"] in (True, "True") for r in meta["native_records"]])
    if not interface.any() or not np.array_equal(bundle["interface_count"],
            np.asarray([interface[row[:length]].sum() for row, length in zip(indices, lengths)])):
        raise ValueError(f"Native interface definition disagrees: {path}")
    if np.any(np.isnan(errors)) or np.any(errors < 0):
        raise ValueError(f"Invalid RMSD values: {path}")
    # Invalid outputs still occupy their planned draw slots.
    bundle["rmsd_A"][bundle["status"] != "ok"] = np.inf
    order = np.argsort(bundle["hotspot_id"])
    for key in ("hotspot_id", "rmsd_A", "status"):
        bundle[key] = bundle[key][order]
    bundle["interface"] = interface
    return bundle


def retained_indices(row):
    if not row.get("retained_ranges"):
        return list(range(int(row["receptor_length"])))
    return [index for part in row["retained_ranges"].split(",")
            for start, end in [map(int, part.split("-"))] for index in range(start - 1, end)]


def overlay_bundle(original, changed):
    """Replace each changed hotspot once, retaining original membership and order."""
    for key in WINDOW_KEYS:
        if not np.array_equal(original[key], changed[key]):
            raise ValueError(f"Replacement native/sample schema differs: {key}")
    left, right = original["metadata"], changed["metadata"]
    for key in ("complex_id", "model", "generated_length", "index_base", "atoms", "native_records", "peptide_edges"):
        if left[key] != right[key]:
            raise ValueError(f"Replacement reference differs: {key}")
    for key in ("seed", "samples_per_hotspot", "reference_type", "peptide_length",
                "native_interface_cutoff_A", "hotspot_distance_max_A", "require_positive_receptor_sasa"):
        if left["settings"].get(key) != right["settings"].get(key):
            raise ValueError(f"Replacement scientific setting differs: {key}")
    model = left["model"]
    if left["settings"].get(model) != right["settings"].get(model):
        raise ValueError("Replacement model settings differ")
    positions = {h: i for i, h in enumerate(original["hotspot_id"])}
    old_rows = {r["hotspot_id"]: r for r in left["task_rows"]}
    new_rows = {r["hotspot_id"]: r for r in right["task_rows"]}
    for index, hotspot in enumerate(changed["hotspot_id"]):
        if hotspot not in positions:
            raise ValueError(f"Replacement hotspot is outside original membership: {hotspot}")
        old, new = old_rows[hotspot], new_rows[hotspot]
        for key in ("receptor_sequence", "receptor_chain", "peptide_chain", "internal_residue",
                    "source_residue", "source_insertion_code", "source_chain", "input_chain", "receptor_length"):
            if str(old.get(key, "")) != str(new.get(key, "")):
                raise ValueError(f"Replacement receptor identity differs: {hotspot}: {key}")
        if retained_indices(old) != retained_indices(new):
            raise ValueError(f"Replacement receptor selection differs: {hotspot}")
        if json.loads(old.get("segments_json") or "[]") != json.loads(new.get("segments_json") or "[]"):
            raise ValueError(f"Replacement receptor segments differ: {hotspot}")
        for key in ("rmsd_A", "status"):
            original[key][positions[hotspot]] = changed[key][index]
    return original


def covered_count(best, bundle, length, threshold):
    matched = (bundle["window_length"] == length) & (best < threshold)
    positions = np.unique(bundle["native_indices"][matched, :length])
    return int(bundle["interface"][positions].sum())


def target_resamples(bundle, generators, lengths, prefixes=PREFIXES):
    """Return paired target counts with axes repeat, length, budget, threshold."""
    errors = bundle["rmsd_A"]
    counts = np.zeros((len(SEEDS), len(lengths), len(prefixes), len(THRESHOLDS)), dtype=int)
    output, valid = np.zeros((len(SEEDS), len(prefixes)), dtype=int), np.zeros((len(SEEDS), len(prefixes)), dtype=int)
    hotspots = np.arange(len(errors))[:, None]
    for repeat, generator in enumerate(generators):
        orders = np.stack([generator.permutation(errors.shape[1]) for _ in errors])
        best = np.minimum.accumulate(errors[hotspots, orders].min(axis=0), axis=0)
        statuses = bundle["status"][hotspots, orders]
        output[repeat] = np.cumsum((statuses != "missing").sum(axis=0))[np.asarray(prefixes) - 1]
        valid[repeat] = np.cumsum((statuses == "ok").sum(axis=0))[np.asarray(prefixes) - 1]
        for li, length in enumerate(lengths):
            for pi, prefix in enumerate(prefixes):
                for ti, threshold in enumerate(THRESHOLDS):
                    counts[repeat, li, pi, ti] = covered_count(best[prefix - 1], bundle, length, threshold)
    return counts, output, valid


def check_endpoint(bundle, row):
    best = bundle["rmsd_A"].min(axis=(0, 1))
    total = int(bundle["interface"].sum())
    if int(row["Interface_residues"]) != total:
        raise ValueError("Original endpoint interface denominator differs")
    for threshold in (1.0, 1.5, 2.0):
        column = f"Coverage_{threshold:.1f}A_pct".replace(".", "p")
        measured = 100 * covered_count(best, bundle, 1, threshold) / total
        if not np.isclose(measured, float(row[column]), rtol=0, atol=1e-6):
            raise ValueError(f"Original endpoint disagrees with coverage.csv: {row['Target']}: {column}")


def analyze_model(input_dir, model, baseline=None, targets=None):
    changed_paths = {p.parent.name: p for p in input_dir.glob("*/complete_rmsd.npz")}
    original_dir = (baseline or input_dir)
    original_paths = {p.parent.name: p for p in original_dir.glob("*/complete_rmsd.npz")}
    if not original_paths or not set(changed_paths) <= set(original_paths):
        raise ValueError(f"Replacement targets are outside the original cohort: {model}")
    with (original_dir / "coverage.csv").open(newline="") as handle:
        endpoints = {r["Target"]: r for r in csv.DictReader(handle)}
    if set(endpoints) != set(original_paths):
        raise ValueError(f"Original coverage.csv target membership differs: {model}")
    if targets is not None:
        targets = set(targets)
        if not targets or not targets <= set(original_paths):
            raise ValueError("Requested targets must be a nonempty subset of the completed cohort")
        original_paths = {cid: path for cid, path in original_paths.items() if cid in targets}
    generators = [np.random.default_rng(seed) for seed in SEEDS]
    all_counts, all_fractions, provenance = [], [], []
    outputs, valids = [], []
    denominator, hotspots, replaced = 0, 0, 0
    identity = None
    for cid, path in sorted(original_paths.items()):
        bundle = load_bundle(path)
        meta = bundle["metadata"]
        current = (meta["model"], meta["settings"].get("reference_type", "linear"),
                   meta["generated_length"], meta["settings"]["seed"])
        if meta["complex_id"] != cid or current[0] != model or (identity and current != identity):
            raise ValueError(f"Inconsistent model/reference/length/seed/target: {path}")
        identity = current
        lengths = tuple(range(1, min(5, identity[2]) + 1))
        check_endpoint(bundle, endpoints[cid])
        replacement = None
        changed_hotspots = []
        if baseline and cid in changed_paths:
            replacement = changed_paths[cid]
            changed = load_bundle(replacement)
            changed_hotspots = changed["hotspot_id"].tolist()
            overlay_bundle(bundle, changed)
        counts, output, valid = target_resamples(bundle, generators, lengths)
        total = int(bundle["interface"].sum())
        all_counts.append(counts)
        all_fractions.append(counts / total)
        outputs.append(output)
        valids.append(valid)
        denominator += total
        hotspots += len(bundle["hotspot_id"])
        replaced += len(changed_hotspots)
        provenance.append({"target": cid, "original_npz": str(path.resolve()),
                           "replacement_npz": str(replacement.resolve()) if replacement else None,
                           "hotspots": bundle["hotspot_id"].tolist(), "replaced_hotspots": changed_hotspots,
                           "interface_residues": total, "endpoint_counts": counts[0, :, -1].tolist()})
    macro = 100 * np.mean(all_fractions, axis=0)
    pooled = np.sum(all_counts, axis=0)
    output, valid = np.sum(outputs, axis=0), np.sum(valids, axis=0)
    if np.any(np.diff(macro, axis=2) < -1e-10) or not np.all(macro[:, :, -1] == macro[0, :, -1]):
        raise ValueError("Nested budget monotonicity or full-budget replicate agreement failed")
    mean, sd = macro.mean(axis=0), macro.std(axis=0, ddof=1)
    sd[np.ptp(macro, axis=0) == 0] = 0
    rows = []
    for ri, seed in enumerate(SEEDS):
        for li, length in enumerate(lengths):
            for pi, prefix in enumerate(PREFIXES):
                for ti, threshold in enumerate(THRESHOLDS):
                    rows.append({"Model": model, "Length": length, "Samples": prefix, "Seed": seed,
                                 "RMSD_A": threshold, "Macro_coverage_pct": macro[ri, li, pi, ti],
                                 "Micro_coverage_pct": 100 * pooled[ri, li, pi, ti] / denominator,
                                 "Covered_residues": int(pooled[ri, li, pi, ti]),
                                 "Interface_residues": denominator, "Targets": len(original_paths),
                                 "Hotspots": hotspots, "Planned_samples": hotspots * prefix,
                                 "Output_count": int(output[ri, pi]), "Valid_count": int(valid[ri, pi])})
    metadata = {"model": model, "reference": identity[1], "generated_length": identity[2],
                "generation_seed": identity[3],
                "input_condition": str(input_dir.resolve()),
                "baseline_condition": str(baseline.resolve()) if baseline else None,
                "targets": len(original_paths), "hotspots": hotspots, "replaced_hotspots": replaced,
                "interface_residues": denominator, "seeds": SEEDS, "sample_points": PREFIXES,
                "thresholds_A": THRESHOLDS, "lengths": lengths,
                "metric": "Union of native interface residues in whole-window RMSD < threshold matches",
                "center": "Equal-target mean, then mean across five nested random subsamples",
                "spread": "Sample standard deviation across five resamples (ddof=1)",
                "invalid_samples": "Retained in the 100-slot pool; zero coverage",
                "original_endpoint_checks": "All target endpoints match original coverage.csv at 1/1.5/2 A",
                "provenance": provenance}
    return mean, sd, rows, metadata


def figure_rows(mean, sd, lengths):
    table = []
    for length in lengths:
        for ti, threshold in enumerate(THRESHOLDS):
            for pi, prefix in enumerate(PREFIXES):
                row = {} if lengths == (1,) else {"Length": length}
                row.update(Samples=prefix, RMSD_A=threshold, Mean_pct=mean[length - 1, pi, ti],
                           SD_pct=sd[length - 1, pi, ti])
                table.append(row)
    return table


def draw(mean, sd, lengths, metadata, destination, work_dir, stem):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    try:
        from audit_panel_alignment import require_matplotlib_panel_alignment
    except ImportError:
        require_matplotlib_panel_alignment = None

    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"],
                         "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": .8, "legend.frameon": False, "pdf.fonttype": 42})
    columns = min(2, len(lengths))
    rows = (len(lengths) + columns - 1) // columns
    fig, axes = plt.subplots(rows, columns, figsize=(9.2, 7.2 if rows == 2 else 4.7), squeeze=False)
    fig.subplots_adjust(left=.095, right=.98, bottom=.12, top=.80, wspace=.20, hspace=.44)
    for position, (ax, length) in enumerate(zip(axes.flat, lengths)):
        for ti, (threshold, color, marker) in enumerate(zip(THRESHOLDS, COLORS, MARKERS)):
            y, spread = mean[length - 1, :, ti], sd[length - 1, :, ti]
            ax.fill_between(PREFIXES, y - spread, y + spread, color=color, alpha=.16, linewidth=0)
            ax.plot(PREFIXES, y, color=color, marker=marker, markersize=4.5, linewidth=1.8,
                    label=f"RMSD < {threshold:.1f} Å")
        ax.set(xlim=(0, 107), ylim=(0, 104), xticks=PREFIXES, yticks=range(0, 101, 20))
        if len(lengths) > 1:
            ax.set_title(f"{length}-residue continuous window", fontsize=12, pad=10)
            ax.text(-.10, 1.07 if rows == 1 else 1.14, "abcd"[position], transform=ax.transAxes, fontsize=12,
                    fontweight="bold", ha="left", va="top")
        ax.grid(axis="y", color="#E8E8E8", linewidth=.6)
        ax.set_axisbelow(True)
    for ax in list(axes.flat)[len(lengths):]:
        fig.delaxes(ax)
    model = {"rfd4": "RFD4", "boltzgen": "BoltzGen", "rfd": "RFdiffusion"}.get(metadata["model"], metadata["model"])
    label = "backbone coverage" if lengths == (1,) else "continuous-window coverage"
    title = f"{model} {metadata['reference']} {metadata['generated_length']}mer, seed {metadata['generation_seed']}: {label}"
    fig.suptitle(title, y=.985, fontsize=14)
    fig.supxlabel("Generated backbones per hotspot", y=.025, fontsize=11)
    fig.supylabel("Mean interface coverage (%)", x=.015, fontsize=11)
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.5, .925), ncol=4, fontsize=10)
    fig.canvas.draw()
    if require_matplotlib_panel_alignment is not None:
        require_matplotlib_panel_alignment(fig, json_out=work_dir / f"{metadata['model']}_{stem}.alignment.json", strict=True)
    fig.savefig(destination / f"{stem}.png", dpi=300, facecolor="white")
    fig.savefig(destination / f"{stem}.pdf", facecolor="white")
    plt.close(fig)
    write_csv(destination / f"{stem}.csv", figure_rows(mean, sd, lengths))


def _guard_final_publish(destination: Path, allow_final_publish: bool) -> None:
    repo_root = Path(__file__).resolve().parents[4]
    final_root = (repo_root / "final").resolve()
    resolved = destination.expanduser().resolve()
    if (resolved == final_root or resolved.is_relative_to(final_root)) and not (
        allow_final_publish or os.environ.get("FRAGSTITCH_ALLOW_FINAL_PUBLISH") == "1"
    ):
        raise PermissionError(
            f"Refusing to publish inside repo final/ ({resolved}) without explicit "
            "--allow-final-publish or FRAGSTITCH_ALLOW_FINAL_PUBLISH=1"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=None, help="Override figure output dir (defaults to <input>/figures)")
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--allow-final-publish", action="store_true", help="Explicitly authorize writing inside repo final/")
    args = parser.parse_args()
    destination = (
        args.output_dir.expanduser().resolve()
        if args.output_dir is not None
        else (args.input.expanduser().resolve() / "figures")
    )
    _guard_final_publish(destination, args.allow_final_publish)
    models = sorted({load_bundle(p)["metadata"]["model"] for p in args.input.glob("*/complete_rmsd.npz")})
    if not models:
        parser.error("No compact NPZ model directories found")
    args.work_dir.mkdir(parents=True, exist_ok=True)
    for model in models:
        mean, sd, rows, metadata = analyze_model(args.input, model, args.baseline)
        write_csv(args.work_dir / f"{model}_resamples.csv", rows)
        (args.work_dir / f"{model}_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
        destination.mkdir(parents=True, exist_ok=True)
        draw(mean, sd, (1,), metadata, destination, args.work_dir, "backbone_coverage")
        draw(mean, sd, tuple(metadata["lengths"][1:]), metadata, destination, args.work_dir, "window_coverage")
        print(f"{args.input.name}/{model}: {metadata['targets']} targets, {metadata['hotspots']} hotspots, "
              f"{metadata['replaced_hotspots']} replaced; original endpoints verified", flush=True)


if __name__ == "__main__":
    main()
