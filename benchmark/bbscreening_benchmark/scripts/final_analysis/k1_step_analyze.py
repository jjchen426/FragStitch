"""Measure final intrinsic 5mer geometry and the saved native CA trajectories."""

import importlib.util
import json
import argparse
from pathlib import Path

import numpy as np
import yaml
from rfproteina.flow_matching.product_space_flow_matcher import get_schedule_tsr_safe


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
source = HERE / "geometry_quality.py"
spec = importlib.util.spec_from_file_location("intrinsic_geometry_analysis", source)
geometry = importlib.util.module_from_spec(spec)
spec.loader.exec_module(geometry)
from table_io import write_csv
TIMING = "x1 is predicted at t_pre; xt is the post-update state at t_post. Displacement compares this saved pair."
SERIALIZATION_TOLERANCE_A = 0.01


def distribution(values):
    values = np.asarray(values).reshape(-1)
    values = values[np.isfinite(values)]
    assert len(values), "No finite metric values"
    return dict(count=len(values), mean=float(values.mean()),
                **dict(zip(("min", "p05", "median", "p95", "max"),
                           np.quantile(values, [0, .05, .5, .95, 1]).tolist())))


def read_backbone(path):
    model = geometry.common.read_structure(path)[0]
    chains = [(chain.name, geometry.common.backbone_residues(chain)) for chain in model]
    peptides = [(name, residues) for name, residues in chains if len(residues) == 5]
    assert len(peptides) == 1, f"Expected one five-residue peptide in {path}"
    chain_name, residues = peptides[0]
    return geometry.common.backbone(residues), chain_name, ca_atoms(model)


def ca_atoms(model):
    keys, coordinates = [], []
    for chain in model:
        for residue in chain:
            atoms = [atom for atom in residue if atom.name == "CA"]
            assert len(atoms) == 1, f"Expected one CA for {chain.name}/{residue.seqid}"
            keys.append((chain.name, residue.seqid.num, residue.seqid.icode))
            coordinates.append(list(atoms[0].pos))
    assert len(keys) == len(set(keys)), "Duplicate CA residue identifiers"
    return keys, np.asarray(coordinates)


def read_trajectories(path, raw_dir, peptide_chain, final_ca, expected_atoms, expected_steps):
    example_id = path.name.split("_generated.cif")[0]
    trajectory_path = raw_dir / "diagnostic_trajectories" / (example_id + ".npz")
    with np.load(trajectory_path, allow_pickle=False) as saved:
        assert str(saved["sample_id"]) == example_id
        assert str(saved["coordinate_units"]) == "angstrom"
        np.testing.assert_array_equal(saved["iteration"], expected_steps)
        mask = saved["peptide_mask"]
        assert mask.dtype == bool and mask.shape == (expected_atoms,) and mask.sum() == 5
        assert saved["token_chain"].shape == saved["token_res_id"].shape == (expected_atoms,)
        np.testing.assert_array_equal(saved["token_chain"] == peptide_chain, mask)
        assert len(set(zip(saved["token_chain"], saved["token_res_id"]))) == expected_atoms
        x1, xt = saved["x1_ca_A"], saved["xt_ca_A"]
    assert x1.shape == xt.shape == (len(expected_steps), expected_atoms, 3), (trajectory_path, x1.shape, xt.shape)
    assert np.isfinite(x1).all() and np.isfinite(xt).all(), trajectory_path
    final_keys, final_coordinates = final_ca
    final_mask = np.asarray([key[0] == peptide_chain for key in final_keys])
    assert len(final_keys) == expected_atoms and final_mask.sum() == 5
    receptor_final, receptor_xt = final_coordinates[~final_mask], xt[-1, ~mask]
    final_distances = np.linalg.norm(receptor_final[:, None] - receptor_final[None, :], axis=-1)
    xt_distances = np.linalg.norm(receptor_xt[:, None] - receptor_xt[None, :], axis=-1)
    receptor_pairwise_max = float(np.abs(final_distances - xt_distances).max())
    # The native writer reinstates conditioned receptor geometry before frame alignment.
    receptor_aligned, receptor_rmsd = geometry.analysis.align_peptide(
        receptor_xt, receptor_final, xt[-1, mask])
    peptide_final, peptide_xt = final_coordinates[final_mask], xt[-1, mask]
    receptor_aligned_discrepancy = np.linalg.norm(receptor_aligned - peptide_final, axis=-1)
    aligned, peptide_rmsd = geometry.analysis.align_peptide(peptide_xt, peptide_final, peptide_xt)
    discrepancy = np.linalg.norm(aligned - peptide_final, axis=-1)
    peptide_final_distances = np.linalg.norm(peptide_final[:, None] - peptide_final[None, :], axis=-1)
    peptide_xt_distances = np.linalg.norm(peptide_xt[:, None] - peptide_xt[None, :], axis=-1)
    peptide_pairwise_max = float(np.abs(peptide_final_distances - peptide_xt_distances).max())
    assert peptide_pairwise_max <= SERIALIZATION_TOLERANCE_A, (path, "peptide_pairwise_max_A", peptide_pairwise_max)
    assert discrepancy.max() <= SERIALIZATION_TOLERANCE_A, (path, "peptide_discrepancy_A", discrepancy)
    checks = dict(last_xt_final_max_A=float(discrepancy.max()), last_xt_peptide_fit_rmsd_A=peptide_rmsd,
                  last_xt_peptide_pairwise_max_A=peptide_pairwise_max,
                  last_xt_receptor_fit_rmsd_A=receptor_rmsd,
                  last_xt_receptor_pairwise_max_A=receptor_pairwise_max,
                  last_xt_receptor_aligned_peptide_max_A=float(receptor_aligned_discrepancy.max()))
    return x1[:, mask], xt[:, mask], checks


def analyze_condition(config, condition, output):
    condition_dir = output / "results" / condition["id"]
    paths = list((condition_dir / "raw").rglob("*_generated.cif*"))
    paths.sort(key=lambda path: int(path.name.split("_generated.cif")[0].rsplit("_", 1)[1]))
    sample_indices = [int(path.name.split("_generated.cif")[0].rsplit("_", 1)[1]) for path in paths]
    assert sample_indices == list(range(config["samples_per_condition"])), sample_indices
    assert all(path.name.startswith(config["hotspot_id"] + "_") for path in paths)
    effective = yaml.safe_load((output / "_work" / condition["id"] / "native_effective_config.yaml").read_text())
    schedule = effective["generation"]["model"]["bb_ca"]["schedule"]
    times = get_schedule_tsr_safe(schedule["mode"], condition["nsteps"], p1=schedule["p"],
                                  tail_steps=schedule.get("tail_steps", 0),
                                  tail_step_multiplier=schedule.get("tail_step_multiplier", 1)).numpy()
    steps = np.asarray([step for step in range(condition["nsteps"])
                        if step % condition["save_every"] == 0 or step == condition["nsteps"] - 1])
    assert len(steps) == 13 and len(times) == condition["nsteps"] + 1
    assert np.all(np.diff(times) > 0) and np.isclose(times[-1], 1)
    backbones, x1_all, xt_all, verification = [], [], [], []
    peptide_chains = set()
    for index, path in zip(sample_indices, paths):
        backbone, peptide_chain, final_ca = read_backbone(path)
        peptide_chains.add(peptide_chain)
        x1, xt, sample_checks = read_trajectories(
            path, condition_dir / "raw", peptide_chain, final_ca, config["receptor_length"] + 5, steps)
        backbones.append(backbone)
        x1_all.append(x1)
        xt_all.append(xt)
        verification.append(dict(sample_index=index, **sample_checks))
    backbones, x1, xt = np.asarray(backbones), np.asarray(x1_all), np.asarray(xt_all)
    metrics, flags = geometry.geometry_metrics(backbones)
    ca_distances = {"x1": np.linalg.norm(np.diff(x1, axis=2), axis=-1),
                    "xt": np.linalg.norm(np.diff(xt, axis=2), axis=-1)}
    displacement = np.linalg.norm(xt - x1, axis=-1)
    displacement_rms = np.sqrt(np.mean(displacement ** 2, axis=-1))
    clean_change = np.linalg.norm(x1 - x1[:, -1:], axis=-1)
    clean_to_final_rms = np.sqrt(np.mean(clean_change ** 2, axis=-1))
    identities = dict(sample_index=np.asarray(sample_indices), generated_path=np.asarray([str(p) for p in paths]))
    np.savez_compressed(condition_dir / "sample_metrics.npz", **identities, **metrics, **flags,
                        backbone_A=backbones, x1_ca_A=x1, xt_ca_A=xt,
                        x1_ca_ca_A=ca_distances["x1"], xt_ca_ca_A=ca_distances["xt"],
                        post_update_state_vs_clean_displacement_A=displacement,
                        post_update_state_vs_clean_rms_A=displacement_rms,
                        clean_prediction_to_final_clean_rms_A=clean_to_final_rms,
                        snapshot_iteration=steps, t_pre=times[steps], t_post=times[steps + 1])
    sample_rows = []
    for index, path, check in zip(sample_indices, paths, verification):
        row = dict(condition=condition["id"], hotspot_id=config["hotspot_id"], **check, generated_path=str(path))
        row.update({name: bool(values[index]) for name, values in flags.items()})
        for name, values in metrics.items():
            values = np.asarray(values[index]).reshape(-1)
            row.update({f"{name}_{position + 1}": float(value) for position, value in enumerate(values)})
        sample_rows.append(row)
    write_csv(condition_dir / "sample_metrics.csv", sample_rows, lineterminator="\r\n")
    count = len(paths)
    summary = dict(condition=condition["id"], k=condition["k"], nsteps=condition["nsteps"], samples=count)
    for name, values in flags.items():
        summary[name] = int(values.sum())
        summary[name + "_pct"] = 100 * float(values.mean())
    summary["last_xt_final_max_A"] = max(row["last_xt_final_max_A"] for row in verification)
    trajectory_rows = []
    for frame, step in enumerate(steps):
        row = dict(condition=condition["id"], k=condition["k"], nsteps=condition["nsteps"],
                   samples=count, frame_index=frame, snapshot_iteration=int(step),
                   t_pre=float(times[step]), t_post=float(times[step + 1]), timing=TIMING)
        for stream, distances in ca_distances.items():
            row.update({f"{stream}_ca_ca_A_{name}": value
                        for name, value in distribution(distances[:, frame]).items()})
        row.update({f"post_update_state_vs_clean_rms_A_{name}": value
                    for name, value in distribution(displacement_rms[:, frame]).items()})
        row.update({f"clean_prediction_to_final_clean_rms_A_{name}": value
                    for name, value in distribution(clean_to_final_rms[:, frame]).items()})
        trajectory_rows.append(row)
    distributions = {}
    for name, values in metrics.items():
        if name == "omega_degrees":
            values = np.minimum(np.abs((values + 180) % 360 - 180), np.abs(values % 360 - 180))
            name = "omega_nearest_cis_trans_deviation_degrees"
        elif name == "tau_c_degrees":
            values = np.abs(values % 360 - 180)
            name = "tau_c_deviation_degrees"
        distributions[name] = distribution(values)
    details = dict(counts=summary, distributions=distributions,
                   peptide_chains=sorted(peptide_chains), schedule=schedule)
    checks = dict(samples=count, frames_per_stream=len(steps), expected_ca_atoms=config["receptor_length"] + 5,
                  peptide_chains=sorted(peptide_chains), sample_indices_complete=True,
                  all_trajectories_finite=True, last_xt_final_max_A=summary["last_xt_final_max_A"],
                  peptide_fit_rmsd_A_max=max(row["last_xt_peptide_fit_rmsd_A"] for row in verification),
                  peptide_pairwise_max_A=max(row["last_xt_peptide_pairwise_max_A"] for row in verification),
                  receptor_fit_rmsd_A_max=max(row["last_xt_receptor_fit_rmsd_A"] for row in verification),
                  receptor_pairwise_max_A=max(row["last_xt_receptor_pairwise_max_A"] for row in verification),
                  receptor_aligned_peptide_max_A=max(row["last_xt_receptor_aligned_peptide_max_A"] for row in verification))
    return summary, details, trajectory_rows, checks, x1[:, 0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args()
    config = yaml.safe_load(args.config.read_text())
    output = ROOT / config["output"]
    results = output / "results"
    summaries, details, trajectory_rows, checks, first_predictions = [], {}, [], {}, {}
    for condition in config["conditions"]:
        summary, detail, trajectories, check, first = analyze_condition(config, condition, output)
        summaries.append(summary)
        details[condition["id"]] = detail
        trajectory_rows.extend(trajectories)
        checks[condition["id"]] = check
        first_predictions[condition["id"]] = first
        print(json.dumps(summary), flush=True)
    reference = config["conditions"][0]["id"]
    first_comparison = {}
    for name, coordinates in first_predictions.items():
        delta = np.linalg.norm(coordinates - first_predictions[reference], axis=-1)
        first_comparison[name] = dict(reference=reference, rms_A=float(np.sqrt(np.mean(delta ** 2))),
                                      max_A=float(delta.max()), equal_within_serialization_tolerance=bool(
                                          delta.max() <= SERIALIZATION_TOLERANCE_A))
    historical = {}
    for condition in ("k1", "k16"):
        path = (ROOT / "runs/rfdscreening/bbscreening_benchmark/rfd4/20261124_tsr_geometry_quality/results/metrics/linear"
                / condition / (config["target"] + ".npz"))
        with np.load(path, allow_pickle=False) as saved:
            selected = saved["hotspot_id"] == config["hotspot_id"].split("_", 1)[1]
            assert selected.sum() == config["samples_per_condition"]
            passed = int(saved["full_backbone_pass"][selected].sum())
        current = details[condition + "_s60"]["counts"]["full_backbone_pass"]
        historical[condition] = dict(source=str(path), samples=int(selected.sum()),
                                    historical_full_backbone_pass=passed, fresh_full_backbone_pass=current,
                                    fresh_minus_historical_pass_count=current - passed)
    write_csv(results / "comparison.csv", summaries, lineterminator="\r\n")
    write_csv(results / "trajectory_summary.csv", trajectory_rows, lineterminator="\r\n")
    (results / "summary.json").write_text(json.dumps(dict(
        hotspot_id=config["hotspot_id"], scope="Standalone linear 5mer intrinsic backbone geometry",
        geometry=geometry.GEOMETRY_SETTINGS, trajectory_timing=TIMING, conditions=details,
        historical_60_step_comparison=historical), indent=2) + "\n")
    (results / "verification.json").write_text(json.dumps(dict(
        status="passed", serialization_tolerance_A=SERIALIZATION_TOLERANCE_A, conditions=checks,
        initial_clean_prediction_comparison=first_comparison,
        initial_comparison_scope="First saved clean predictions; raw initialization states are not saved.",
        final_comparison_frame="Last xt peptide CA rigidly aligned using peptide CA to final CIF frame",
        receptor_comparison_scope="Reported separately because the native writer reinstates conditioned receptor geometry"), indent=2) + "\n")


if __name__ == "__main__":
    main()
