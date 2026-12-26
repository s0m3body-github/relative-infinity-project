"""Challenges fixed after seeing the coarse pitch and sign changes."""
import unittest
from . import refinement as r


class Refinement(unittest.TestCase):
    def test_scale_regulator(self):
        fixed = r.slope(.20, 512, 1.)
        self.assertAlmostEqual(fixed, .99199278, delta=1e-5)
        self.assertLess(abs(r.slope(.20, 512, .25)-1), abs(fixed-1))
        self.assertAlmostEqual(r.slope(.20, 512, 1., comoving=True), 1., delta=1e-8)

    def test_selective_match(self):
        row = r.localized(1280, 1.)
        for i, match in enumerate(row["matches"]):
            self.assertTrue(16 < match["distance"] < 32)
            self.assertAlmostEqual(match["ratios"][i], 1., places=7)
            self.assertGreater(abs(match["ratios"][1-i]-1), .01)
        self.assertLess(row["observations"][0][0]["read"], 0.)
        self.assertGreater(row["observations"][1][0]["read"], 0.)
