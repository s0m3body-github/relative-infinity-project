"""Distinguish rounded correlations from measurements of a bound-state projector."""
import unittest
import numpy as np
from . import walk as w


class Walk(unittest.TestCase):
    def test_histograms(self):
        for i in range(4):
            for reference in (False, True):
                d = w.extract(i, reference)
                self.assertEqual(d["shift"], 0)
                self.assertEqual(d["palette_error"], 0)
                self.assertEqual(d["asymmetry"], 0)
                self.assertTrue(d["lower"] <= d["upper"])
                self.assertTrue(d["sum_range"][0] <= 2 <= d["sum_range"][1])

    def test_counting(self):
        a = w.walk(23, 0, 100, 4.)
        self.assertAlmostEqual(a.trace(), 2.)
        for j, u, g in ((100, 0, 0), (150, 210, 0), (59, 299, 20)):
            x = w.walk(23, j, u, 3., g)
            self.assertAlmostEqual(x.sum(), 2.)
            self.assertLess(np.max(abs(x-w.occupations(23, j, u, 3., g))), 1e-12)

    def test_independent_atoms(self):
        g = w.walk(23, 160, 0, 3.)
        a = g.sum(axis=0)/2
        self.assertLess(np.max(abs(g-2*np.outer(a, a))), 1e-11)

    def test_direction(self):
        x = w.walk(23, 59, 299, 10.9, 20)
        y = w.walk(23, 59, 299, 10.9, -20)
        self.assertLess(np.max(abs(x-y[::-1, ::-1])), 1e-12)
