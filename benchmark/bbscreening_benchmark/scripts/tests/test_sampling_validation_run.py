"""Check that step comparisons preserve the normalized recycling profile."""

import json
import unittest

from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "final_analysis"))
from sampling_validation_run import step_overrides


class StepGridTests(unittest.TestCase):
    def test_native_defaults_are_not_redefined(self):
        self.assertEqual(step_overrides(60), [])

    def test_longer_grids_keep_recycling_depth_and_tail_fraction(self):
        for steps in (120, 240):
            values = dict(value.split("=", 1) for value in step_overrides(steps))
            schedule = json.loads(values["generation.n_recycle_schedule"])
            self.assertEqual(sum(width for width, depth in schedule), steps)
            self.assertEqual(sum(width * depth for width, depth in schedule), steps * 3)
            self.assertEqual([depth for width, depth in schedule], [6, 5, 4, 3, 2, 1])
            self.assertEqual(int(values["generation.model.bb_ca.schedule.tail_steps"]), steps // 6)
            self.assertEqual(values["generation.model.bb_ca.schedule.tail_steps"],
                             values["generation.model.local_latents.schedule.tail_steps"])

    def test_unsupported_grid_is_not_silently_rounded(self):
        with self.assertRaises(ValueError):
            step_overrides(90)


if __name__ == "__main__":
    unittest.main()
