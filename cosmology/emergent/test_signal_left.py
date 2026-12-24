"""A repair packet must be complete for its own study and must never score the full grid."""
import unittest
from . import signal_left as control


class SignalSubset(unittest.TestCase):
    def test_exact_repair_scope(self):
        parts = control.manifest()
        self.assertEqual(len(parts),9)
        self.assertTrue(all("_equal_" in k and "_left_" in k for k in parts))
        self.assertEqual(control.grid(parts),{"part":parts})

    def test_reject_incomplete_duplicate_foreign_and_full(self):
        parts = control.manifest()
        for bad in (parts[:-1],parts+[parts[0]],parts[:-1]+[parts[0].replace("left","right")],
                    control.all_parts()):
            with self.assertRaises(ValueError):
                control.grid(bad)

    def test_score_is_the_subset_detector(self):
        self.assertEqual(control.definition()["stages"][1]["recipe"],control.SCORE)
        self.assertEqual(control.definition()["stages"][0]["recipe"],control.NAME)
