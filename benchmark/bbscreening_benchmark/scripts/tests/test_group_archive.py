"""CPU checks for execution-owner archival and interrupted archive recovery."""
import csv
import glob
import gzip
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmark_model"))
import group_archive as archive


class GroupArchiveTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        (self.root / "settings.yaml").write_text(yaml.safe_dump({
            "final_dir": str(self.root / "final"), "seed": 42, "samples_per_hotspot": 100}))

    def write(self, path, contents="data"):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(contents)
        return path

    def fixture(self, model="rfd4", hotspots=("A1", "A2"), grouped=True):
        work = self.root / "_work" / model / "target"
        work.mkdir(parents=True, exist_ok=True)
        raw = self.root / "results/target"
        raw.mkdir(parents=True, exist_ok=True)
        owner = "target__group00" if grouped else "target_A1" if model == "rfd" else "target"
        stem = "group00" if grouped else "A1" if model == "rfd" else "model"
        hydra = work / (stem + ".hydra")
        command = ["model-python", "native-worker", "seed=42", "num_replicates=100", "batch_size=100"]
        if model == "rfd4":
            command += [f"out_dir={raw}", f"hydra.run.dir={hydra}"]
        elif model == "rfd":
            raw /= "A1"
            raw.mkdir()
            command += [f"inference.output_prefix={raw / 'design'}", f"hydra.run.dir={hydra}"]
        elif grouped:
            command += ["--group", "group00"]
            raw /= "shards/00"
            raw.mkdir(parents=True)
        tasks = []
        for hotspot in hotspots:
            key = "target_" + hotspot
            pattern = (raw / "**" / (key + "_*_generated.cif*") if model == "rfd4" else
                       raw / "design_*.pdb" if model == "rfd" else raw / (key + "_*.cif"))
            task = {"model": model, "row": {"complex_id": "target", "hotspot_id": hotspot,
                    "run_root": str(self.root)}, "command": command,
                    "generated_glob": str(pattern), "sample_regex": r".*_(\d+)\.cif",
                    "summary_path": str(work / (hotspot + ".summary.yaml"))}
            tasks.append(self.write(work / (hotspot + ".task.yaml"), yaml.safe_dump(task)))
        self.write(work / "input.yaml", "target: {}\n")
        self.write(work / "hotspot_groups.yaml", "groups: []\n")
        job = {"key": (model, owner), "complex_id": "target", "work": work, "paths": tasks,
               "log_path": work / (stem + ".log"), "attempts_path": work / (stem + ".generation_attempts.yaml")}
        self.write(job["log_path"], "failed attempt\n")
        self.write(job["attempts_path"], "- batch_size: 100\n")
        self.write(hydra / ".hydra/config.yaml", "seed: 42\n")
        return job, raw

    def test_rfd4_whole_owner_keeps_sibling_shard_and_input_definitions(self):
        job, raw = self.fixture()
        owned = []
        for key in ("target_A1", "target_A2"):
            sample = raw / "inference_samples" / (key + "_0")
            owned.append(self.write(sample / (key + "_0_generated.cif.zst"), ""))
            self.write(sample / "trajectory.npz", "partial companion")
        sibling = self.write(raw / "shards/01/inference_samples/target_A10_0/target_A10_0_generated.cif", "sibling")
        metrics = self.write(raw / "inference_metrics/per_example_metrics.csv", "example_id\ntarget_A1_0\n")
        originals = {p: p.read_bytes() for p in [*job["paths"], job["work"] / "input.yaml",
                                               job["work"] / "hotspot_groups.yaml"]}
        result = archive.archive_group(self.root, job, reason="interrupted", record={"status": "generating"})
        self.assertEqual(result, self.root / "archive/rfd4/target__group00/attempt-0001")
        self.assertTrue(sibling.exists())
        self.assertTrue(all(not path.exists() for path in owned))
        self.assertTrue(all((result / "files" / path.relative_to(self.root)).exists() for path in owned))
        self.assertTrue((result / "files" / metrics.relative_to(self.root)).exists())
        self.assertEqual({p: p.read_bytes() for p in originals}, originals)
        for path in job["paths"]:
            self.assertEqual(glob.glob(yaml.safe_load(path.read_text())["generated_glob"], recursive=True), [])
        self.assertTrue(archive.has_archived_attempts(self.root, "rfd4"))
        self.assertFalse(archive.has_pending_archive(self.root))
        self.assertEqual(archive.archive_group(self.root, job, reason="interrupted"), result)

    def test_rfd4_shared_root_marker_is_copied_without_touching_sibling_metadata(self):
        job, raw = self.fixture()
        marker = self.write(raw.parent / "results_inference_0.csv", "native completed marker")
        sibling_marker = self.write(raw / "shards/results_inference_0.csv", "sibling marker")
        sibling = self.write(raw / "shards/01/inference_samples/target_A10_0/target_A10_0_generated.cif")
        result = archive.archive_group(self.root, job, reason="restart")
        self.assertTrue(marker.exists())
        self.assertEqual((result / "snapshots" / marker.relative_to(self.root)).read_text(),
                         "native completed marker")
        self.assertTrue(sibling_marker.exists())
        self.assertTrue(sibling.exists())

    def test_rfd4_shard_marker_cannot_skip_fresh_owner_and_sibling_samples_survive(self):
        job, raw = self.fixture()
        output = raw / "shards/00"
        for path in job["paths"]:
            task = yaml.safe_load(path.read_text())
            task["command"] = [f"out_dir={output}" if value.startswith("out_dir=") else value
                               for value in task["command"]] + ["job_id=null"]
            path.write_text(yaml.safe_dump(task))
        marker = self.write(output.parent / "results_inference_0.csv", "shared derived marker")
        unrelated = self.write(output.parent / "results_other_0.csv", "other run")
        sibling = self.write(raw / "shards/01/inference_samples/target_A10_0/target_A10_0_generated.cif")
        own = self.write(output / "inference_samples/target_A1_0/target_A1_0_generated.cif")
        result = archive.archive_group(self.root, job, reason="restart")
        self.assertFalse(own.exists())
        self.assertTrue(marker.exists())
        self.assertTrue((result / "snapshots" / marker.relative_to(self.root)).exists())
        self.assertTrue(unrelated.exists())
        self.assertTrue(sibling.exists())
        # The scheduler assigns an owner-specific metadata name after archival.
        command = yaml.safe_load(job["paths"][0].read_text())["command"]
        command += [f"run_name_={job['key'][1]}"]
        self.assertFalse(archive._rfd4_completion_marker(command).exists())
        self.assertEqual(list((output / "inference_samples").glob("*/*_generated.cif*")), [])

    def test_rfd4_marker_uses_saved_effective_names_and_current_overrides(self):
        job, raw = self.fixture()
        task = yaml.safe_load(job["paths"][0].read_text())
        command = task["command"]
        hydra = Path(next(value.split("=", 1)[1] for value in command if value.startswith("hydra.run.dir=")))
        self.write(hydra / ".hydra/config.yaml", "run_name_: custom\njob_id: 3\n")
        self.assertEqual(archive._rfd4_completion_marker(command), raw.parent / "results_custom_3.csv")
        command += [f"run_name_={job['key'][1]}", "job_id=null"]
        task["command"] = command
        for path in job["paths"]:
            saved = yaml.safe_load(path.read_text());saved["command"] = command
            path.write_text(yaml.safe_dump(saved))
        marker = self.write(raw.parent / f"results_{job['key'][1]}_0.csv", "current completion")
        old = self.write(raw.parent / "results_custom_3.csv", "other named run")
        archive.archive_group(self.root, job, reason="restart")
        self.assertFalse(marker.exists())
        self.assertTrue(old.exists())

    def test_rfd_companion_only_and_owner_records_are_preserved(self):
        job, raw = self.fixture("rfd", ("A1",), grouped=False)
        companion = self.write(raw / "design_42.trb", "partial binary companion")
        summary = self.write(job["work"] / "A1.summary.yaml", "status: partial_budget\n")
        result = archive.archive_group(self.root, job, reason="failed")
        for path in (companion, summary, job["log_path"], job["attempts_path"],
                     job["work"] / "A1.hydra/.hydra/config.yaml"):
            self.assertFalse(path.exists())
            self.assertTrue((result / "files" / path.relative_to(self.root)).exists())

    def test_boltzgen_moves_only_owned_samples_and_group_batch_history(self):
        job, raw = self.fixture("boltzgen")
        own = self.write(raw / "target_A1_00.cif", "invalid structure")
        companion = self.write(raw / "target_A1_00.npz", "companion")
        sibling = self.write(raw / "target_A10_00.cif", "sibling")
        history = self.write(job["work"] / "group00.batch_attempts.yaml", "status: failed\n")
        other = self.write(job["work"] / "group01.batch_attempts.yaml", "status: complete\n")
        result = archive.archive_group(self.root, job, reason="failed")
        for path in (own, companion, history):
            self.assertFalse(path.exists())
            self.assertTrue((result / "files" / path.relative_to(self.root)).exists())
        self.assertTrue(sibling.exists())
        self.assertTrue(other.exists())

    def test_shared_analysis_rows_survive_and_stale_aggregates_are_archived(self):
        job, raw = self.fixture()
        destination = self.root / "results/analysis/target"
        destination.mkdir(parents=True)
        rows = [{"hotspot_id": "A1", "value": "invalid"}, {"hotspot_id": "A10", "value": "0.1234567890123"}]
        for name in archive.DETAIL_TABLES:
            opener = gzip.open if name.endswith(".gz") else open
            with opener(destination / name, "wt", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
        aggregates = [*(destination / name for name in archive.TARGET_AGGREGATES),
                      destination.parent / "coverage.csv", destination.parent / "recall.csv"]
        for path in aggregates:
            self.write(path, "old aggregate or cache")
        result = archive.archive_group(self.root, job, reason="restart")
        for name in archive.DETAIL_TABLES:
            opener = gzip.open if name.endswith(".gz") else open
            with opener(destination / name, "rt", newline="") as handle:
                self.assertEqual(list(csv.DictReader(handle)), [rows[1]])
            self.assertTrue((result / "analysis_before" / (destination / name).relative_to(self.root)).exists())
        self.assertTrue(all(not path.exists() for path in aggregates))
        self.assertFalse((self.root / "final").exists())

    def test_crash_before_journal_does_not_block_the_next_attempt(self):
        job, raw = self.fixture("rfd", ("A1",), grouped=False)
        sample = self.write(raw / "design_42.pdb")
        with patch.object(archive, "_save", side_effect=OSError("interrupted before journal")):
            with self.assertRaisesRegex(OSError, "before journal"):
                archive.archive_group(self.root, job, reason="failed")
        self.assertTrue(sample.exists())
        result = archive.archive_group(self.root, job, reason="failed")
        self.assertEqual(result.name, "attempt-0002")
        self.assertFalse(sample.exists())
        self.assertFalse(archive.has_pending_archive(self.root))

    def test_interrupted_move_recovers_without_rearchiving_or_mixing_samples(self):
        job, raw = self.fixture()
        for key in ("target_A1", "target_A2"):
            self.write(raw / "inference_samples" / (key + "_0") / (key + "_0_generated.cif"))
        original_move = archive._move
        calls = []
        def interrupted(source, destination):
            original_move(source, destination)
            calls.append(source)
            if len(calls) == 1:
                raise OSError("simulated controller interruption after rename")
        with patch.object(archive, "_move", side_effect=interrupted):
            with self.assertRaisesRegex(OSError, "interruption"):
                archive.archive_group(self.root, job, reason="failed")
        self.assertTrue(archive.has_pending_archive(self.root, "rfd4"))
        archive.recover_pending_archives(self.root)
        self.assertFalse(archive.has_pending_archive(self.root))
        result = archive.archive_group(self.root, job, reason="failed")
        self.assertEqual(result.name, "attempt-0001")
        for path in job["paths"]:
            self.assertFalse(glob.glob(yaml.safe_load(path.read_text())["generated_glob"], recursive=True))
        self.assertEqual(len(list((self.root / "archive/rfd4/target__group00").glob("attempt-*"))), 1)


if __name__ == "__main__":
    unittest.main()
