"""Tests of ideal separations, index coverage and physical cost accounting."""
import unittest
from itertools import combinations
import numpy as np
from . import threshold as th


class Threshold(unittest.TestCase):
    def test_normalized_gap(self):
        for m in (2, 3, 4, 8, 10, 11, 16, 32, 63, 128):
            def point(j):
                p = abs(j)/m
                return complex(-np.sign(j)*p*np.sqrt(p*(1-p)), p*p)
            z = [point(j) for j in th.states(m)]
            self.assertEqual(len(set(z)), 2*m)
            self.assertAlmostEqual(min(th.norm(u-v) for u, v in combinations(z, 2)), th.gap(m))

    def test_leading_boundary(self):
        for m in (4, 8, 16):
            for mode in ("time", "angle"):
                b, t = th.bracket(m, mode, 1, 1.)
                self.assertAlmostEqual(th.gap(m)*th.current(b)*t/3, 1e-6, places=14)

    def test_rotation(self):
        x = np.arange(-4096, 4096)/128
        self.assertEqual(th.budget(x, np.zeros_like(x), .5), (0., 0.))
        for p in (0., .5, 1.):
            self.assertEqual(th.budget(x, th.B, p), th.budget(x, -th.B, p))
