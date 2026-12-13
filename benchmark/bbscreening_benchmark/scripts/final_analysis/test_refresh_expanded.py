"""Check physical-source filtering and complete supplemented target selection."""

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import refresh_expanded as refresh


class RefreshTest(unittest.TestCase):
    def test_partial_import_preserves_provenance_and_refuses_generated_base(self):
        with tempfile.TemporaryDirectory() as temporary:
            root, supplement = Path(temporary) / "base", Path(temporary) / "supplement"
            relative = Path("results/analysis_filtered/target/complete_rmsd.npz")
            source, destination = supplement / relative, root / relative
            source.parent.mkdir(parents=True)
            destination.parent.mkdir(parents=True)
            row = {"complex_id": "target", "hotspot_id": "h1"}
            metadata = {"model": "rfd", "complex_id": "target", "complete_budget": False,
                        "task_rows": [row], "task_paths": [str(supplement / "task.yaml")]}
            np.savez(source, metadata_json=json.dumps(metadata), geometry_status=[["passed", "missing"]])
            np.savez(destination, geometry_status=[["missing", "missing"]])
            with patch.object(refresh, "expected_targets", return_value={"target": {"h1": row}}), \
                 patch.object(refresh, "_validate_hotspot") as validate:
                refresh.import_partial_diagnostics(root, supplement)
                validate.assert_called_once_with(row, row, "rfd", source)
                self.assertEqual(source.read_bytes(), destination.read_bytes())
                with self.assertRaisesRegex(ValueError, "already has generated samples"):
                    refresh.import_partial_diagnostics(root, supplement)

    def test_supplement_filters_both_sources_and_remeasures_selected_target(self):
        with tempfile.TemporaryDirectory() as temporary:
            repository = Path(temporary)
            relative = "experiment/base"
            root = repository / "runs/rfdscreening" / relative
            supplement = root.parent / "supplement"
            for source in (root, supplement):
                (source / "_work/rfd").mkdir(parents=True)
            jobs = [
                (root, "rfd", "base", [root / "_work/rfd/base.task.yaml"], {}),
                (root, "rfd", "merged", [root / "_work/rfd/first.task.yaml",
                                          supplement / "_work/rfd/second.task.yaml"], {}),
            ]
            with patch.object(refresh, "REPOSITORY", repository), \
                 patch.object(refresh, "filter_run") as run_filter, \
                 patch.object(refresh, "complete_target_jobs", return_value=jobs) as selector, \
                 patch.object(refresh, "expected_targets", return_value={"merged": {"h1": {}, "h2": {}}}), \
                 patch.object(refresh, "ProcessPoolExecutor", ThreadPoolExecutor), \
                 patch.object(refresh, "filter_target", return_value="filtered") as target_filter, \
                 patch.object(refresh, "export_final") as export:
                refresh.refresh(relative, "experiment/supplement")
            self.assertEqual(run_filter.call_count, 2)
            run_filter.assert_any_call(root, workers=32, model="rfd")
            run_filter.assert_any_call(supplement, workers=32, model="rfd")
            selector.assert_called_once_with(root, [supplement])
            target_filter.assert_called_once_with(*jobs[1], ["h1", "h2"])
            export.assert_called_once_with(root, repository / "final/rfdscreening" / (relative + "_filtered"), filtered=True)


if __name__ == "__main__":
    unittest.main()
