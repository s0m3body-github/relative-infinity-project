"""Cross the time and spatial spectral methods, then check the cost of bit records."""
import math
import unittest
import numpy as np
from . import arrival, wait


class Exposure(unittest.TestCase):
    def test_sine(self):
        for mu in (0., .625, 1.71):
            for tau in (2, 128):
                delays = np.array([0., .25, 65.75, 128.])
                trace, tail = wait.trace(mu, tau, delays, 16)
                static = math.exp(-30*mu)*np.sinh(8*mu)/(8*mu) if mu else 1.
                for w, x in zip(delays, trace):
                    direct = arrival.response([mu], tau, tau+38+w, 64., 768)[0]
                    self.assertLess(abs(x+static-direct), tail+1e-10)
                if mu == 0:
                    np.testing.assert_array_equal(trace, 0.)

    def test_cost(self):
        for gap in (.0001455, .0003):
            short, long = [wait.budget(gap, .98, t) for t in (64., 2000*math.pi/gap)]
            for row in (short, long):
                self.assertLess(row["necessary"], row["sufficient"])
                self.assertEqual(row["sufficient"], 8*row["per_setting"])
                self.assertLessEqual(16*math.exp(-2*row["per_setting"]*row["epsilon"]**2), .05000001)
                self.assertAlmostEqual(2*math.asin(math.sqrt(8)*row["epsilon"]), row["delta"])
            self.assertLess(long["sufficient"], short["necessary"])
            with self.assertRaises(ValueError):
                wait.budget(gap, .98, 0.)
