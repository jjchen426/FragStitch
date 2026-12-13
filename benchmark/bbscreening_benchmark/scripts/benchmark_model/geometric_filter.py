"""Filter native model outputs before measuring backbone and window coverage."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import yaml
from scipy.spatial import cKDTree

from backbone_geometry import THRESHOLDS, _angles, _dihedrals
from benchmark_common import BACKBONE, heavy_atoms
from reference import reference_data

FILTER_FIELDS = ["Hotspot", "Sample", "Status", "Metric", "Value", "Allowed"]
SUMMARY_FIELDS = ["Target", "Hotspot", "Generated", "Passed", "Geometry_failed", "Invalid"]
# Match the float32 element radii used in fragment_stitch_v3's double-precision audit.
BACKBONE_VDW_RADII = np.array([1.55, 1.70, 1.70, 1.52], dtype=np.float32).astype(float)
# All-atom diffusion models (RFD4, BoltzGen) output full-atom diffused receptors;
# RFdiffusion v1 (rfd) outputs backbone-only receptor atoms and uses the crystal reference.
DIFFUSED_RECEPTOR_MODELS = frozenset({"rfd4", "boltzgen"})


def receptor_clash_source(model):
    """Return 'diffused_output' for all-atom diffusion models and 'reference_crystal' for RFD1."""
    return "diffused_output" if model in DIFFUSED_RECEPTOR_MODELS else "reference_crystal"


def _chains_heavy_atoms(chains, source_label):
    xyz, radii, labels = [], [], []
    for chain in chains:
        for residue in chain:
            if residue.is_water():
                continue
            for atom in heavy_atoms(residue).values():
                label = f"{chain.name}{residue.seqid}{atom.name}"
                radius = float(atom.element.vdw_r)
                if not np.isfinite(radius) or radius <= 0 or atom.element.name in ("X", ""):
                    raise ValueError(f"Invalid van der Waals radius for {label} "
                                     f"({atom.element.name}) in {source_label}")
                xyz.append([atom.pos.x, atom.pos.y, atom.pos.z])
                radii.append(radius)
                labels.append(label)
    if not len(xyz):
        raise ValueError(f"Receptor contains no heavy atoms in {source_label}")
    return np.asarray(xyz, dtype=float), np.asarray(radii, dtype=float), labels


def diffused_receptor_clash_data(chains, source_label="diffused output"):
    """Extract raw (xyz, radii, labels) for all non-water heavy atoms of the diffused receptor."""
    return _chains_heavy_atoms(chains, source_label)


def receptor_clash_index(row, model, alignment_backbone):
    """Index the full reference receptor in the coordinate frame used for RMSD."""
    if model is None:
        if ("pdb_path" in row or not row.get("reference_json") or row.get("source_protein")
                or reference_data(row["reference_json"]).get("source_protein")):
            raise ValueError("Full-length receptor clash filtering requires pdb_path")
        # Synthetic references without a source structure supply only the NPZ backbone.
        xyz = alignment_backbone.reshape(-1, 3)
        radii = np.tile(BACKBONE_VDW_RADII, len(alignment_backbone))
        labels = [f"{row.get('receptor_chain', '')}{i + 1}{atom}" for i in range(len(alignment_backbone))
                  for atom in BACKBONE]
    else:
        if row.get("reference_json"):
            chains = [chain for chain in model if chain.name != row["peptide_chain"]]
        else:
            chains = [chain for chain in model if chain.name == row["receptor_chain"]]
        xyz, radii, labels = _chains_heavy_atoms(chains, row["pdb_path"])
    if not len(xyz):
        raise ValueError("Full-length reference receptor contains no heavy atoms")
    return cKDTree(xyz), np.asarray(radii, dtype=float), labels


def check_receptor_clashes(xyz, receptor):
    """Return the deepest relative overlap for each clashing peptide backbone atom."""
    first, receptor_radii, labels = receptor
    points = xyz.reshape(-1, 3)
    radii = np.tile(BACKBONE_VDW_RADII, len(xyz))
    fraction = THRESHOLDS["receptor_vdw_fraction"]
    if isinstance(first, cKDTree):
        search_radii = np.nextafter(fraction * (radii + receptor_radii.max()), np.inf)
        neighbors = first.query_ball_point(points, search_radii, return_sorted=True)
        failures = []
        for i, hits in enumerate(neighbors):
            if not hits:
                continue
            limits = fraction * (radii[i] + receptor_radii[hits])
            squared = np.sum((points[i] - first.data[hits]) ** 2, axis=1)
            worst = np.argmin(squared / limits**2)
            if squared[worst] < limits[worst]**2:
                residue, atom = divmod(i, len(BACKBONE))
                metric = f"Receptor_clash_{BACKBONE[atom]}{residue + 1}_{labels[hits[worst]]}"
                failures.append((metric, float(np.sqrt(squared[worst])), f">={limits[worst]:.4g}"))
        return failures
    # Fast exact bounding-box prefilter + vectorized distance check for per-sample diffused receptors.
    rec_xyz = first
    margin = float(np.nextafter(fraction * (radii.max() + receptor_radii.max()), np.inf))
    lo = points.min(axis=0) - margin
    hi = points.max(axis=0) + margin
    mask = np.all((rec_xyz >= lo) & (rec_xyz <= hi), axis=1)
    idx = np.flatnonzero(mask)
    if not len(idx):
        return []
    sub_xyz = rec_xyz[idx]
    sub_rad = receptor_radii[idx]
    diff = points[:, None, :] - sub_xyz[None, :, :]
    dist_sq = np.einsum("ijk,ijk->ij", diff, diff)
    limits = fraction * (radii[:, None] + sub_rad[None, :])
    ratio_sq = dist_sq / (limits * limits)
    worst_cols = np.argmin(ratio_sq, axis=1)
    failures = []
    for i, col in enumerate(worst_cols):
        lim = limits[i, col]
        if dist_sq[i, col] < lim * lim:
            residue, atom = divmod(i, len(BACKBONE))
            metric = f"Receptor_clash_{BACKBONE[atom]}{residue + 1}_{labels[int(idx[col])]}"
            failures.append((metric, float(np.sqrt(dist_sq[i, col])), f">={lim:.4g}"))
    return failures


def check_backbone(coordinates, *, receptor=None):
    """Check intrinsic geometry and, with a reference index, receptor clashes.

    Return (metric, measured value, allowed range) with one-based peptide positions.
    An empty list passes.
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
            metric = f"{'Adjacent' if adjacent else 'Nonadjacent'}_{BACKBONE[first]}{i + 1}_{BACKBONE[second]}{j + 1}_A"
            failures.append((metric, float(distances[first, second]), f">={cutoff:g}"))
    if receptor is not None:
        failures.extend(check_receptor_clashes(xyz, receptor))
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
