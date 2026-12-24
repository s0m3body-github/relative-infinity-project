"""Reconstruct selected margin inequalities without changing measured widths."""

import unittest
import numpy as np
from . import flight_conflict as fc


class Conflict(unittest.TestCase):
    def test_allowed(self):
        a = np.array([[[1.0, 10.0]], [[0.8, 1.0]], [[0.5, 2.0]]])
        labels = [(1, 2, 3, dict(lower=0.48, observed=0.5, upper=0.52))]
        self.assertIsNone(fc.bound(a, labels, np.array([0, 1, 2])))
        t = fc.bound(a[[0, 2]], labels, np.array([0, 2]))
        self.assertLess(t["maximum"], 0)
        self.assertEqual(t["edges"][0][:4], (1, 2, 3, "lower"))

    def test_coherent_selection(self):
        self.assertEqual(fc.COHERENT, (0, 5, 6, 7))
        self.assertTrue(
            all(not fc.fs.fm.FAMILIES[j].startswith("time") for j in fc.COHERENT)
        )
