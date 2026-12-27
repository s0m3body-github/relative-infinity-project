"""An isolated change of basis is removable. Two additive changes need not be."""
import unittest
from . import link as l


class Link(unittest.TestCase):
    def test_explicit_coordinates(self):
        for kind in ("full", "both", "cross", "triple"):
            self.assertLess(l.direct_check(8, kind), 2e-10)

    def test_positions(self):
        for panel in range(1, 5):
            row = l.walk_test(panel)
            self.assertFalse(row["flags"])
            self.assertLess(row["error"], 2e-11)

    def test_coherent_counterexample(self):
        x = l.probes()
        self.assertLess(x["history"], 2e-12)
        self.assertLess(x["restored"], 2e-12)
        self.assertGreater(x["coherent"], .01)
        self.assertGreater(x["spin"], .01)

    def test_no_triple_access(self):
        r = l.trial(128, 12, .55, "triple", True)
        self.assertLess(r["odd"][-1]["decoded"]["flip"], 1e-20)
        self.assertFalse(r["flags"])

    def test_full_undo(self):
        r = l.trial(128, 12, .4, "full")
        for parity in ("even", "odd"):
            self.assertLess(r[parity][-1]["decoded"]["flip"], 1e-20)
            self.assertGreater(r[parity][-1]["raw"]["flip"], 1e-8)
