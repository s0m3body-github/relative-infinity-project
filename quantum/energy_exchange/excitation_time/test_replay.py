"""Check the signed comparison and the integrity of the exported record."""
from copy import deepcopy
import json
from pathlib import Path
import unittest

from .replay import compare, misses


class RecordTest(unittest.TestCase):
    def setUp(self):
        self.record = json.loads(Path(__file__).with_name("results.json").read_text())

    def test_shared_miss(self):
        for model in ("exchange", "published"):
            self.assertEqual(misses(self.record["panels"], model), ["e"])
            self.assertLess(self.record["panels"]["e"][model]["z"], -2)
        long = self.record["panels"]["g"]
        self.assertAlmostEqual(long["weak_meter"]["ratio"], -.838, delta=.001)
        self.assertAlmostEqual(long["audit"]["reductions"]["linear"], -.951, delta=.001)

    def test_reject_changed_trace_and_missing_panel(self):
        for edit in ("sample", "panel", "nonfinite"):
            changed = deepcopy(self.record)
            if edit == "sample":
                changed["panels"]["g"]["trace"]["measured_mrad"][0] += .01
            elif edit == "panel":
                del changed["panels"]["c"]
            else:
                changed["panels"]["a"]["measured"] = float("nan")
            with self.assertRaises(AssertionError):
                compare(changed, self.record)
