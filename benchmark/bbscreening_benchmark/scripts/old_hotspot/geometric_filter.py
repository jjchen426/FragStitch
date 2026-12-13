"""Filter native model outputs before measuring backbone and window coverage."""

# Edit screening limits here. All boundaries are inclusive; distances use angstroms.
THRESHOLDS = {
    "N_CA_A": [1.35, 1.55],
    "CA_C_A": [1.40, 1.65],
    "C_O_A": [1.15, 1.35],
    "C_N_A": [1.20, 1.45],
    "CA_CA_trans_A": [3.50, 4.10],
    "CA_CA_cis_A": [2.70, 3.40],
    "CA_C_N_deg": [105.0, 130.0],
    "C_N_CA_deg": [110.0, 135.0],
    "omega_max_deviation_deg": 30.0,
    "carbonyl_max_deviation_deg": 35.0,
    "adjacent_min_A": 1.65,
    "nonadjacent_min_A": 1.80,
}

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import yaml

FILTER_FIELDS = ["Hotspot", "Sample", "Status", "Metric", "Value", "Allowed"]
SUMMARY_FIELDS = ["Target", "Hotspot", "Generated", "Passed", "Geometry_failed", "Invalid"]
ATOMS = ("N", "CA", "C", "O")


def _angles(first, center, last):
    one, two = first - center, last - center
    denominator = np.linalg.norm(one, axis=1) * np.linalg.norm(two, axis=1)
    values = np.full(len(first), np.nan)
    valid = denominator != 0
    cosine = np.sum(one[valid] * two[valid], axis=1) / denominator[valid]
    values[valid] = np.degrees(np.arccos(np.clip(cosine, -1, 1)))
    return values


def _dihedrals(first, second, third, fourth):
    middle = third - second
    n1, n2 = np.cross(second - first, middle), np.cross(middle, fourth - third)
    d1, d2, dm = (np.linalg.norm(v, axis=1) for v in (n1, n2, middle))
    valid = (d1 != 0) & (d2 != 0) & (dm != 0)
    values = np.full(len(first), np.nan)
    u1, u2, um = n1[valid] / d1[valid, None], n2[valid] / d2[valid, None], middle[valid] / dm[valid, None]
    values[valid] = np.degrees(np.arctan2(np.sum(np.cross(u1, u2) * um, axis=1), np.sum(u1 * u2, axis=1)))
    return values


def check_backbone(coordinates):
    """Return every violation as (metric, measured value, allowed range).

    Positions are one-based in the generated linear peptide. An empty list passes.
    """
    xyz = np.asarray(coordinates, dtype=float)
    if xyz.ndim != 3 or xyz.shape[1:] != (4, 3) or len(xyz) == 0:
        raise ValueError("Expected a nonempty (length, 4, 3) N/CA/C/O backbone")
    if not np.isfinite(xyz).all():
        return [("Nonfinite_coordinates", int((~np.isfinite(xyz)).sum()), "0")]
    failures = []

    def check(values, name, labels):
        low, high = THRESHOLDS[name]
        for i in np.flatnonzero(~np.isfinite(values) | (values < low) | (values > high)):
            failures.append((f"{name}[{labels[i]}]", float(values[i]), f"{low:g}..{high:g}"))

    positions = [str(i + 1) for i in range(len(xyz))]
    internal = np.linalg.norm(np.diff(xyz, axis=1), axis=2)
    for column, name in enumerate(("N_CA_A", "CA_C_A", "C_O_A")):
        check(internal[:, column], name, positions)
    left, right = xyz[:-1], xyz[1:]
    junctions = [f"{i + 1}-{i + 2}" for i in range(len(left))]
    check(np.linalg.norm(left[:, 2] - right[:, 0], axis=1), "C_N_A", junctions)
    check(_angles(left[:, 1], left[:, 2], right[:, 0]), "CA_C_N_deg", junctions)
    check(_angles(left[:, 2], right[:, 0], right[:, 1]), "C_N_CA_deg", junctions)
    omega = _dihedrals(left[:, 1], left[:, 2], right[:, 0], right[:, 1])
    cis = np.abs((omega + 180) % 360 - 180) <= THRESHOLDS["omega_max_deviation_deg"]
    trans = np.abs(omega % 360 - 180) <= THRESHOLDS["omega_max_deviation_deg"]
    ca_distance = np.linalg.norm(left[:, 1] - right[:, 1], axis=1)
    for i, value in enumerate(omega):
        if not (cis[i] or trans[i]):
            failures.append((f"Omega_deg[{junctions[i]}]", float(value),
                             f"within {THRESHOLDS['omega_max_deviation_deg']:g} of 0 or 180"))
        names = ([name for name, matched in (("CA_CA_cis_A", cis[i]), ("CA_CA_trans_A", trans[i])) if matched]
                 or ["CA_CA_cis_A", "CA_CA_trans_A"])
        if not any(THRESHOLDS[name][0] <= ca_distance[i] <= THRESHOLDS[name][1] for name in names):
            allowed = " or ".join(f"{THRESHOLDS[name][0]:g}..{THRESHOLDS[name][1]:g}" for name in names)
            failures.append((f"CA_CA_A[{junctions[i]}]", float(ca_distance[i]), allowed))
    carbonyl = _dihedrals(left[:, 1], left[:, 2], right[:, 0], left[:, 3])
    for i in np.flatnonzero(~np.isfinite(carbonyl) |
                            (np.abs(carbonyl % 360 - 180) > THRESHOLDS["carbonyl_max_deviation_deg"])):
        failures.append((f"Carbonyl_deg[{junctions[i]}]", float(carbonyl[i]),
                         f"within {THRESHOLDS['carbonyl_max_deviation_deg']:g} of 180"))
    for i, j in combinations(range(len(xyz)), 2):
        adjacent = j == i + 1
        cutoff = THRESHOLDS["adjacent_min_A" if adjacent else "nonadjacent_min_A"]
        distances = np.linalg.norm(xyz[i, :, None] - xyz[j, None, :], axis=2)
        if adjacent:
            distances[2, 0] = np.inf
        for first, second in np.argwhere(distances < cutoff):
            metric = f"{'Adjacent' if adjacent else 'Nonadjacent'}_{ATOMS[first]}{i + 1}_{ATOMS[second]}{j + 1}_A"
            failures.append((metric, float(distances[first, second]), f">={cutoff:g}"))
    return failures


def summary_rows(bundle, target):
    statuses = bundle["geometry_status"]
    return [dict(zip(SUMMARY_FIELDS, [target, str(hotspot),
                int(np.count_nonzero(row != "missing")), int(np.count_nonzero(row == "passed")),
                int(np.count_nonzero(row == "filtered")), int(np.count_nonzero(row == "invalid"))]))
            for hotspot, row in zip(bundle["hotspot_id"], statuses)]


def filter_target(root, model, target, paths, settings, expected_hotspots):
    from compact_rmsd import measure_target
    bundle = measure_target(paths, settings, filter_geometry=True)
    metadata = json.loads(str(bundle["metadata_json"]))
    metadata["complete_budget"] = (set(bundle["hotspot_id"]) == set(expected_hotspots)
                                   and not np.any(bundle["status"] == "missing"))
    bundle["metadata_json"] = np.asarray(json.dumps(metadata, ensure_ascii=False))
    destination = Path(root) / "results/analysis_filtered" / target
    destination.mkdir(parents=True, exist_ok=True)
    temporary = destination / "complete_rmsd.npz.tmp"
    with temporary.open("wb") as handle:
        np.savez_compressed(handle, **bundle)
    temporary.replace(destination / "complete_rmsd.npz")
    counts = summary_rows(bundle, target)
    return f"{model}/{target}: " + ", ".join(f"{key}={sum(row[key] for row in counts)}" for key in SUMMARY_FIELDS[2:])


def filter_run(root, workers=1, *, model=None):
    from benchmark_common import read_run_settings
    from export_final import MODELS, _validate_hotspot, expected_targets
    root = Path(root).resolve()
    directory = root / "results"
    if not directory.is_dir():
        raise ValueError("Expected an existing RUN/results directory")
    if workers < 1:
        raise ValueError("workers must be positive")
    settings = read_run_settings(root)
    models = settings.get("models", [])
    model = model or settings.get("model") or (models[0] if len(models) == 1 else None)
    if model not in MODELS:
        raise ValueError("Specify --model or save a single model in settings.yaml")
    expected = expected_targets(root, model)
    selected = {}
    for path in sorted((root / "_work" / model).glob("*/*.task.yaml")):
        task = yaml.safe_load(path.read_text())
        row = task["row"]
        target, hotspot = row["complex_id"], row["hotspot_id"]
        if task["model"] != model or hotspot not in expected.get(target, {}):
            raise ValueError(f"Task is outside the requested model/input membership: {path}")
        if not Path(task["generated_glob"]).resolve().is_relative_to(directory):
            raise ValueError(f"Task outputs are outside the supplied model directory: {path}")
        _validate_hotspot(row, expected[target][hotspot], model, path)
        selected.setdefault(target, []).append(path)
    if not selected:
        raise ValueError(f"No native task definitions in {root / '_work' / model}")
    jobs = [(root, model, target, paths, settings, sorted(expected[target])) for target, paths in selected.items()]
    if workers == 1:
        for job in jobs:
            print(filter_target(*job), flush=True)
    else:
        with ProcessPoolExecutor(max_workers=workers) as executor:
            futures = [executor.submit(filter_target, *job) for job in jobs]
            for future in as_completed(futures):
                print(future.result(), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Single-model benchmark RUN directory")
    parser.add_argument("--model", choices=("rfd4", "rfd", "boltzgen"))
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    filter_run(args.root, args.workers, model=args.model)
