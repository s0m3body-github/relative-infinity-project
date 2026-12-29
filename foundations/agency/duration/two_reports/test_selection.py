"""Decompose selection without treating overlapping triples as independent."""
from itertools import combinations
import unittest

import numpy as np
from . import selection as s


class SelectionTest(unittest.TestCase):
    def test_change_in_mix(self):
        # The second cell stops contributing. Triples in the first are identical.
        n = np.array([[4, 1], [1, 0]])
        y = np.array([[8., 7.], [2., 0.]])
        row = s.decompose(n, y)
        self.assertAlmostEqual(row[1]["expected"], 2.)
        self.assertEqual(row[1]["within"], 0.)
        self.assertEqual(row[1]["cells"], 1)
        self.assertAlmostEqual(row[1]["mix"], -1.)

    def test_thinning(self):
        # Five trials, ten triples. Enumerate all ten ways to retain three trials.
        totals = []
        for i, _ in enumerate(combinations(range(5), 3)):
            counts = np.array([[10, 1], [1, 1]])
            areas = np.array([[45., 2.], [float(i), 2.]])
            step = s.decompose(counts, areas)[1]
            totals.append(step["within"])
            self.assertAlmostEqual(step["mix"]+step["within"], (i+2)/2 - 47/11)
        self.assertAlmostEqual(sum(totals), 0.)

    def test_wrong_subset(self):
        with self.assertRaises(ValueError):
            s.decompose(np.array([[1], [2]]), np.zeros((2, 1)))
