"""The improved attitude must predict exactly the old reserved clock differences."""

import copy
import unittest

from simulator import parity
from simulator.evidence import evaluate


class TestRotation(unittest.TestCase):
    def test_matched_lunar_samples_and_unchanged_reference(self):
        (old,) = evaluate(case="lunar-rigid-rotation")
        (new,) = evaluate(case="lunar-combined-rotation")
        self.assertTrue(parity.same_measurement(old, new))
        self.assertEqual(len(new["comparison"]["points"]), 358)
        self.assertEqual(new["calibration"]["training_points"], 3676)
        self.assertLess(new["calibration"]["last_training"], "2019")
        self.assertEqual(new["refinement"]["nights"], 80)
        self.assertLess(new["refinement"]["equal_night_rms_m"], 0.0007)
        self.assertAlmostEqual(new["metrics"]["equal_night_rms_m"], 0.05934, places=5)
        self.assertAlmostEqual(new["fine"]["equal_night_rms_m"], 0.05929, places=5)
        self.assertGreater(old["metrics"]["equal_night_rms_m"], 20)
        self.assertEqual(new["standard"], old["standard"])
        rows = [
            r
            for r in parity.assess([old, new], "ideal")["targets"]
            if r["case"] == old["case"]
        ]
        self.assertEqual(rows[0]["replay"], new["case"])
        for key in ("criterion", "calibration"):
            altered = copy.deepcopy(new)
            altered[key] = None
            self.assertFalse(parity.same_measurement(old, altered))
