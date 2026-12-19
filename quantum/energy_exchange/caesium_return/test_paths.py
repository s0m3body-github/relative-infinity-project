"""Checks on the ideal pulse sequence, the observation and the plotted curves."""
from math import pi
import unittest

from . import paths


class ReturnTest(unittest.TestCase):
    def test_turnaround(self):
        routes = list(paths.routes())
        self.assertEqual(len(routes), 2048)
        self.assertEqual(max(abs(x) for x, *_ in routes), 5)
        for site in (-5, 5):
            spins = [s for x, s, *_ in routes if x == site]
            self.assertEqual(len(spins), 2)
            self.assertEqual(spins[0], spins[1])

    def test_phase_limits(self):
        self.assertAlmostEqual(paths.interfere(0)[0], 1)
        for phi in (0., .21, .789, 1.27, pi/2, 2.4):
            self.assertAlmostEqual(sum(paths.interfere(phi).values()), 1)
        for site in (-5, 5):
            self.assertAlmostEqual(paths.interfere(pi/2)[site], 1/512)

    def test_same_return_and_shared_miss(self):
        scores = paths.compare()
        self.assertEqual(scores["misses"], {"homogeneous": [1, 5], "thermal": []})
        self.assertEqual(scores["upper"], 1/512)
        self.assertAlmostEqual(scores["lower_edge"], .003103)
        self.assertLess(scores["upper"], scores["lower_edge"])
        self.assertAlmostEqual(scores["bins"][5]["thermal"], .01039528, places=7)
        self.assertAlmostEqual(scores["bound_z"], -2.24122, places=4)
        self.assertAlmostEqual(scores["bins"][0]["observed"], .421319)
