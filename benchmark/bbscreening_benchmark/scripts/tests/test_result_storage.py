"""Check lossless storage updates, live ownership and historical identities."""

import gzip
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import yaml

SCRIPTS = Path(__file__).resolve().parents[1] / "benchmark_model"
sys.path.insert(0, str(SCRIPTS))
import compact_rmsd
from result_storage import Relocation, compress_file
import scheduler

spec = importlib.util.spec_from_file_location("storage_bg", SCRIPTS / "2_run_bg.py")
bg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bg)


class ResultStorageTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)

    def test_compressed_outputs_keep_sample_slots_and_companion_ownership(self):
        raw = self.root / "raw"
        raw.mkdir()
        for index in range(4):
            path = raw / f"target_A1_{index:02d}.cif"
            path.write_bytes(b"lossless native output\n" * 20)
            source, compressed, *_ = compress_file(path)
            self.assertEqual(gzip.decompress(compressed.read_bytes()), source.read_bytes())
            source.unlink()
        self.assertEqual(bg.missing_batches(["target_A1"], raw, 2, 4), ([], 4, False))
        relocation = Relocation(self.root)
        task = relocation.data({"model": "boltzgen", "generated_glob": str(raw / "target_A1_*.cif"),
                                "sample_regex": r"target_A1_(\d+)\.cif"})
        slots = compact_rmsd.sample_paths([task], 4)[0]
        self.assertEqual(set(slots), set(range(4)))
        task_file = self.root / "task.yaml"
        task_file.write_text(yaml.safe_dump(task))
        job = {"paths": [task_file], "samples_per_hotspot": 4, "key": ("boltzgen", "target")}
        self.assertTrue(scheduler.output_budget_complete(job))
        task_file.write_text(yaml.safe_dump({"generated_glob": str(raw / "design_*.pdb")}))
        (raw / "design_0.trb.gz").write_bytes(gzip.compress(b"native metadata"))
        self.assertTrue(scheduler.has_owned_outputs({**job, "key": ("rfd", "target")}))

    def test_metadata_updates_preserve_ids_numbers_and_hardlinks(self):
        old, new = self.root / "old.cif", self.root / "new.cif.gz"
        identity = str(old) + "|MODEL=1:0|CHAIN=B"
        relocation = Relocation(self.root)
        relocation.exact[str(old)] = str(new)
        record = self.root / "prepared_library.json"
        record.write_text(json.dumps({"input_paths": [str(old)], "source_id": identity,
                                      "fragments": [{"source_id": identity, "path": str(old)}]}))
        self.assertTrue(relocation.rewrite_file(record))
        data = json.loads(record.read_text())
        self.assertEqual(data["input_paths"], [str(new)])
        self.assertEqual(data["fragments"][0], {"source_id": identity, "path": str(new)})
        cache, final = self.root / "cache.npz", self.root / "final.npz"
        numbers = np.array([np.nan, np.inf, 0.1], dtype=np.float32)
        np.savez_compressed(cache, generated_path=np.array([[str(old)]]), rmsd=numbers,
                            metadata_json=np.array(json.dumps({"source_id": identity, "path": str(old)})))
        os.link(cache, final)
        relocation.rewrite_npz([cache, final])
        self.assertEqual(cache.stat().st_ino, final.stat().st_ino)
        with np.load(final, allow_pickle=False) as arrays:
            np.testing.assert_array_equal(arrays["rmsd"], numbers)
            self.assertEqual(str(arrays["generated_path"][0, 0]), str(new))
            self.assertEqual(json.loads(str(arrays["metadata_json"]))["source_id"], identity)

    def test_conflicting_compressed_output_preserves_original(self):
        path = self.root / "sample.trb"
        path.write_bytes(b"original")
        path.with_suffix(".trb.gz").write_bytes(gzip.compress(b"different"))
        with self.assertRaises(ValueError):
            compress_file(path)
        self.assertEqual(path.read_bytes(), b"original")

    def test_merge_preserves_revised_output_and_can_resume(self):
        source, destination = self.root / "old", self.root / "current"
        old_paths, new_paths, rows, tasks = [], [], [], []
        for hotspot in ("A1", "A2"):
            relative = Path(f"results/target/inference_samples/target_{hotspot}_0/target_{hotspot}_0_generated.cif.zst")
            old = source / relative
            old.parent.mkdir(parents=True, exist_ok=True)
            old.write_bytes(b"old " + hotspot.encode())
            row = {"complex_id": "target", "hotspot_id": hotspot, "run_root": str(source)}
            task = source / f"_work/rfd4/target/{hotspot}.task.yaml"
            task.parent.mkdir(parents=True, exist_ok=True)
            task.write_text(yaml.safe_dump({"row": row, "generated_glob": str(old), "command": []}))
            task.with_name(f"{hotspot}.summary.yaml").write_text("status: complete_budget\n")
            rows.append(row)
            tasks.append(str(task))
            old_paths.append([str(old)])
            if hotspot == "A2":
                new = destination / relative
                new.parent.mkdir(parents=True, exist_ok=True)
                new.write_bytes(b"revised A2")
                new_paths.append([str(new)])
            else:
                new_paths.append([str(old)])
        for run, paths in ((source, old_paths), (destination, new_paths)):
            cache = run / "results/analysis/target/complete_rmsd.npz"
            cache.parent.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(cache, generated_path=np.array(paths), rmsd=np.array([1., 2.]),
                                metadata_json=np.array(json.dumps({"task_rows": rows, "task_paths": tasks})))
        relocation = Relocation(self.root)
        relocation.merge(source, destination)
        self.assertEqual(Path(new_paths[1][0]).read_bytes(), b"revised A2")
        files = relocation.rewrite([destination])
        self.assertEqual(len(relocation.retired), 1)
        self.assertFalse(relocation.protected_retired_paths(files))
        resumed = Relocation(self.root)
        resumed.merge(source, destination)
        self.assertEqual(resumed.retired, relocation.retired)
        self.assertEqual(resumed.counts["inherited_structures"], 1)
        history = destination / "_work/migration/old_hotspot"
        source_table = history / "results/analysis/target/samples.csv"
        source_record = {"source": str(source_table), "complex_id": "target", "hotspot_id": "A1"}
        expected = str(destination / "_work/rfd4/target/A1.summary.yaml")
        self.assertEqual(resumed.data(source_record)["source"], expected)
        self.assertEqual(resumed.data(source_record)["original_source"],
                         str(source / "results/analysis/target/samples.csv"))
        sources = destination / "sources.csv"
        sources.write_text(f"source,complex_id,hotspot_id\n{source_table},target,A1\n")
        self.assertTrue(resumed.rewrite_file(sources))
        self.assertIn(expected, sources.read_text())
        self.assertIn("original_source", sources.read_text())
        replaced_record = dict(source_record, hotspot_id="A2")
        self.assertEqual(resumed.data(replaced_record), replaced_record)


if __name__ == "__main__":
    unittest.main()
