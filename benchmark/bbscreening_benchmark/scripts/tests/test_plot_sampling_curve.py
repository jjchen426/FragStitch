"""Check random nested sampling on small synthetic coverage evidence."""

import importlib.util
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import yaml


SOURCE = Path(__file__).resolve().parents[1] / "final_analysis/plot_sampling_curve.py"
SPEC = importlib.util.spec_from_file_location("sampling_curve_under_test", SOURCE)
curve = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(curve)

SEEDS = (42, 43, 44, 45, 46)
PREFIXES = (1, 10, 20, 30, 50, 75, 100)
THRESHOLDS = (2.5, 2.0, 1.5, 1.0)
LENGTHS = (1, 2, 3, 4, 5)


class SamplingCurveTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name) / "run"
        self.final = Path(temporary.name) / "final"
        (self.root / "_work/inputs").mkdir(parents=True)
        (self.root / "settings.yaml").write_text("{}\n")
        self.interfaces = {"case_a": tuple(range(1, 8)), "case_b": (1, 2, 3)}
        self.hotspots = ("A1", "A2")
        self.boundary_slot = int(np.random.default_rng(42).permutation(100)[0])
        self.tables = self.make_tables()

    def error(self, cid, hotspot, sample, position, length, boundary_only=False):
        if boundary_only:
            return 2.0 if (cid, hotspot, sample, position, length) == (
                "case_a", "A1", self.boundary_slot, 1, 1) else 3.0
        if cid == "case_a" and position == 7:
            return 3.0
        hit = (position * 13 + self.hotspots.index(hotspot) * 29
               + (17 if cid == "case_b" else 0)) % 100
        return (.5 if sample == hit else 3.0) + .3 * (length - 1)

    def case_covered(self, cid, chosen, threshold, length, boundary_only=False):
        return sum(any(self.error(cid, hotspot, int(sample), position, length, boundary_only) < threshold
                       for hotspot, indices in chosen.items() for sample in indices)
                   for position in self.interfaces[cid])

    def make_tables(self, boundary_only=False):
        tables = {self.root / "_work/inputs/hotspots_mapping.csv": [
            {"complex_id": cid, "hotspot_id": hotspot}
            for cid in reversed(self.interfaces) for hotspot in reversed(self.hotspots)]}
        for cid, interface in self.interfaces.items():
            case = self.final / cid
            tables[case / "residue_coverage.csv"] = [
                {"native_index": str(position), "is_interface": "True"} for position in interface
            ] + [{"native_index": "999", "is_interface": "False"}]
            tables[case / "samples.csv"] = [
                {"hotspot_id": hotspot, "sample_index": str(index), "status": "ok"}
                for hotspot in (*self.hotspots, "A999") for index in range(100)]
            tables[case / "sample_residue_rmsd.csv.gz"] = [
                {"hotspot_id": hotspot, "sample_index": str(index), "native_index": str(position),
                 **{f"best_run{length}_max_rmsd_A": str(
                     self.error(cid, hotspot, index, position, length, boundary_only)
                     if hotspot != "A999" and position != 999 else 0.0)
                    for length in LENGTHS}}
                for hotspot in (*self.hotspots, "A999") for index in range(100)
                for position in (*interface, 999)]
            tables[case / "coverage.csv"] = [
                {"complete_budget": "True", "prefix": str(prefix), "threshold_A": str(threshold),
                 "min_run_length": str(length), "covered_interface_residues": str(self.case_covered(
                     cid, {hotspot: range(prefix) for hotspot in self.hotspots}, threshold, length,
                     boundary_only))}
                for prefix in (10, 25, 50, 100) for threshold in THRESHOLDS for length in LENGTHS]
        return tables

    def calculate(self, tables=None, **kwargs):
        with patch.object(curve, "read_csv", side_effect=lambda path: (tables or self.tables)[path]):
            return curve.coverage_rows(self.root, self.final, PREFIXES, THRESHOLDS,
                                       cohort=["case_b", "case_a"], min_run_lengths=LENGTHS,
                                       seeds=SEEDS, **kwargs)

    def test_independent_hotspot_permutations_nested_prefixes_and_oracle(self):
        generator = np.random.default_rng
        streams = []

        class RecordedGenerator:
            def __init__(self, seed):
                self.seed = seed
                self.rng = generator(seed)
                self.permutations = []
                streams.append(self)

            def permutation(self, count):
                values = self.rng.permutation(count)
                self.permutations.append(values.copy())
                return values

        with patch.object(curve.np.random, "default_rng", side_effect=RecordedGenerator):
            rows = self.calculate()
        self.assertEqual([stream.seed for stream in streams], list(SEEDS))
        for stream in streams:
            self.assertEqual(len(stream.permutations), 4)
            for values in stream.permutations:
                np.testing.assert_array_equal(np.sort(values), np.arange(100))
                for left, right in zip(PREFIXES, PREFIXES[1:]):
                    self.assertLessEqual(set(values[:left]), set(values[:right]))
            self.assertEqual(len({tuple(values) for values in stream.permutations}), 4)
        indexed = {(int(row["resample_seed"]), int(row["prefix"]), float(row["threshold_A"]),
                    int(row["min_run_length"])): row for row in rows}
        self.assertEqual(len(rows), len(SEEDS) * len(PREFIXES) * len(THRESHOLDS) * len(LENGTHS))
        self.assertEqual(len(indexed), len(rows))
        for seed in SEEDS:
            rng = generator(seed)
            permutations = {cid: {hotspot: rng.permutation(100) for hotspot in sorted(self.hotspots)}
                            for cid in sorted(self.interfaces)}
            for prefix in PREFIXES:
                for threshold in THRESHOLDS:
                    for length in LENGTHS:
                        covered = {cid: self.case_covered(cid, {h: v[:prefix] for h, v in hot.items()},
                                                         threshold, length)
                                   for cid, hot in permutations.items()}
                        actual = indexed[seed, prefix, threshold, length]
                        self.assertAlmostEqual(actual["macro_coverage"], sum(
                            value / len(self.interfaces[cid]) for cid, value in covered.items()) / 2)
                        self.assertAlmostEqual(actual["micro_coverage"], sum(covered.values()) / 10)
                        self.assertEqual(actual["covered_interface_residues"], sum(covered.values()))
                        self.assertEqual(actual["planned_samples"], 4 * prefix)
                        self.assertEqual(actual["output_count"], 4 * prefix)
                        self.assertEqual(actual["valid_count"], 4 * prefix)

    def test_reproducibility_order_invariance_and_full_budget_convergence(self):
        rows = self.calculate()
        self.assertEqual(rows, self.calculate())
        shuffled = {path: list(reversed(values)) for path, values in self.tables.items()}
        with patch.object(curve, "read_csv", side_effect=lambda path: shuffled[path]):
            reordered = curve.coverage_rows(self.root, self.final, PREFIXES, THRESHOLDS,
                                            cohort=["case_a", "case_b"], min_run_lengths=LENGTHS,
                                            seeds=SEEDS)
        self.assertEqual(rows, reordered)
        summary = curve.summarize_resamples(rows)
        for row in summary:
            if int(row["prefix"]) != 100:
                continue
            matched = [r for r in rows if r["prefix"] == 100 and r["threshold_A"] == row["threshold_A"]
                       and r["min_run_length"] == row["min_run_length"]]
            self.assertEqual(len(matched), 5)
            self.assertEqual(len({r["macro_coverage"] for r in matched}), 1)
            self.assertAlmostEqual(row["macro_coverage"], matched[0]["macro_coverage"])
            self.assertEqual(row["macro_coverage_sd"], 0.0)
            self.assertEqual(row["micro_coverage_sd"], 0.0)

    def test_strict_threshold_excludes_exactly_two_angstroms(self):
        rows = self.calculate(self.make_tables(boundary_only=True))
        selected = {r["threshold_A"]: r for r in rows
                    if r["resample_seed"] == 42 and r["prefix"] == 1 and r["min_run_length"] == 1}
        self.assertEqual(selected[2.0]["covered_interface_residues"], 0)
        self.assertEqual(selected[2.5]["covered_interface_residues"], 1)
        self.assertAlmostEqual(selected[2.5]["macro_coverage"], 1 / 14)
        self.assertAlmostEqual(selected[2.5]["micro_coverage"], 1 / 10)

    def test_boltzgen_routes_complete_cases_and_keeps_invalid_sample_slots(self):
        tables = self.make_tables()
        case = self.final / "case_a"
        for row in tables[self.final / "case_b/coverage.csv"]:
            row["complete_budget"] = "False"
        for row in tables[case / "samples.csv"]:
            if row["hotspot_id"] == "A1" and int(row["sample_index"]) == self.boundary_slot:
                row["status"] = "invalid"
        tables[case / "sample_residue_rmsd.csv.gz"] = [
            row for row in tables[case / "sample_residue_rmsd.csv.gz"]
            if (row["hotspot_id"], int(row["sample_index"])) != ("A1", self.boundary_slot)]
        for row in tables[case / "coverage.csv"]:
            chosen = {hotspot: [i for i in range(int(row["prefix"]))
                                if hotspot != "A1" or i != self.boundary_slot]
                      for hotspot in self.hotspots}
            row["covered_interface_residues"] = str(self.case_covered(
                "case_a", chosen, float(row["threshold_A"]), int(row["min_run_length"])))
        for cid in self.interfaces:
            path = self.final / cid / "coverage.csv"
            path.parent.mkdir(parents=True)
            path.touch()
        with patch.object(curve, "read_csv", side_effect=tables.__getitem__):
            rows = curve.coverage_rows(self.root, self.final, (1, 10, 100), (2.0,),
                                       seeds=SEEDS, model="boltzgen")
        self.assertEqual(len(rows), 15)
        for row in rows:
            self.assertEqual(row["model"], "boltzgen")
            self.assertEqual(row["complex_ids"], "case_a")
            self.assertEqual(row["included_complexes"], 1)
            self.assertEqual(row["interface_residues"], 7)
            self.assertEqual(row["planned_samples"], 2 * row["prefix"])
            self.assertEqual(row["output_count"], 2 * row["prefix"])
            if row["prefix"] == 100:
                self.assertEqual(row["valid_count"], 199)
        first = next(row for row in rows if row["resample_seed"] == 42 and row["prefix"] == 1)
        self.assertEqual(first["valid_count"], 1)
        self.assertEqual(self.calculate(), self.calculate(model="rfd4"))

    def test_saved_budget_clips_prefixes_and_reads_shared_inputs(self):
        shared = self.root.parent / "shared"
        shared.mkdir()
        (self.root / "settings.yaml").write_text(yaml.safe_dump({
            "samples_per_hotspot": 7, "inputs_dir": str(shared),
        }))
        tables = {path: list(rows) for path, rows in self.tables.items()}
        tables[shared / "hotspots_mapping.csv"] = tables.pop(self.root / "_work/inputs/hotspots_mapping.csv")
        for cid in self.interfaces:
            case = self.final / cid
            for name in ("samples.csv", "sample_residue_rmsd.csv.gz"):
                tables[case / name] = [row for row in tables[case / name] if int(row["sample_index"]) < 7]
            tables[case / "coverage.csv"] = [
                {"complete_budget": "True", "prefix": "7", "threshold_A": str(threshold),
                 "min_run_length": str(length), "covered_interface_residues": str(self.case_covered(
                     cid, {hotspot: range(7) for hotspot in self.hotspots}, threshold, length))}
                for threshold in THRESHOLDS for length in LENGTHS]
        rows = self.calculate(tables)
        self.assertEqual({row["prefix"] for row in rows}, {1, 7})
        self.assertEqual(len(rows), 2 * len(SEEDS) * len(THRESHOLDS) * len(LENGTHS))
        for row in rows:
            self.assertEqual(row["planned_samples"], 4 * row["prefix"])
            self.assertEqual(row["output_count"], 4 * row["prefix"])
        summary = curve.summarize_resamples(rows)
        for row in summary:
            if row["prefix"] == 7:
                self.assertEqual(row["macro_coverage_sd"], 0.0)
                self.assertEqual(row["micro_coverage_sd"], 0.0)
        with patch.object(curve.plt.Figure, "savefig") as savefig:
            curve.save_plot([row for row in summary if row["min_run_length"] == 1],
                            [row for row in rows if row["min_run_length"] == 1], self.root / "seven_samples")
        self.assertEqual(savefig.call_count, 3)

    def test_summary_uses_arithmetic_means_and_sample_standard_deviations(self):
        template = self.calculate()[0]
        counts = [0, 1, 1, 2, 3]
        rows = [{**template, "resample": i + 1, "resample_seed": seed,
                 "macro_coverage": count / 10, "micro_coverage": count / 20,
                 "covered_interface_residues": count, "fully_covered_complexes": count % 2,
                 "output_count": 10 + count, "valid_count": 5 + count}
                for i, (seed, count) in enumerate(zip(SEEDS, counts))]
        summary = curve.summarize_resamples(rows)
        self.assertEqual(len(summary), 1)
        row = summary[0]
        self.assertEqual(row["resamples"], 5)
        self.assertEqual([int(seed) for seed in str(row["resample_seeds"]).split(";")], list(SEEDS))
        self.assertAlmostEqual(row["macro_coverage"], .14)
        self.assertAlmostEqual(row["micro_coverage"], .07)
        self.assertAlmostEqual(row["macro_coverage_sd"], np.std(np.array(counts) / 10, ddof=1))
        self.assertAlmostEqual(row["micro_coverage_sd"], np.std(np.array(counts) / 20, ddof=1))
        self.assertAlmostEqual(row["covered_interface_residues"], 1.4)
        self.assertAlmostEqual(row["output_count"], 11.4)
        self.assertAlmostEqual(row["valid_count"], 6.4)
        self.assertAlmostEqual(row["fully_covered_complexes"], .6)
        self.assertNotIn("resample", row)
        self.assertNotIn("resample_seed", row)


    def test_external_config_selects_its_run_and_recorded_final_directory(self):
        config_path = self.root.parent / "experiment.yaml"
        config_path.write_text(yaml.safe_dump({"benchmark": {
            "model": "rfd4", "seed": 42, "peptide_length": 5,
            "samples_per_hotspot": 100, "gpu_count": 1, "output_dir": "run",
        }}))
        (self.root / "settings.yaml").write_text(yaml.safe_dump({
            "final_dir": str(self.final), "seed": 42, "samples_per_hotspot": 100, "peptide_length": 5,
        }))
        self.final.mkdir(exist_ok=True)
        with patch.object(curve, "read_csv", side_effect=self.tables.__getitem__), \
                patch.object(curve, "save_plot") as save, \
                patch.object(curve.common, "analysis_root", return_value=self.final):
            curve.main(cohort=list(self.interfaces), config_path=config_path)
        self.assertEqual(save.call_count, 2)
        self.assertEqual([call.args[2] for call in save.call_args_list], [
            self.final / "figures/rfd4_sampling_coverage",
            self.final / "figures/rfd4_sampling_continuous_coverage_2A",
        ])


if __name__ == "__main__":
    unittest.main()
