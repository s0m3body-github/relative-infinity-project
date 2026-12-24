"""Stationary table projections on the archived occurrence of the 40 degree ratio."""

import unittest
import numpy as np
from . import radial_library as l


class Library(unittest.TestCase):
    def test_matrix(self):
        p, t = l.r.load("H", 4)
        keys = l.keys(t)
        self.assertEqual(len(keys), 48)
        self.assertEqual(len({(j, a, ell) for _, j, a, ell in keys}), 48)
        self.assertEqual(keys[0][1:], (1, 1, 1))

    def test_checks(self):
        test = np.array([[[0.2, 0.3], [1.0, 1.0]]])
        self.assertTrue(l.valid(test))
        for x in (np.nan, 0.0, np.inf):
            test[0, 0, 1] = x
            self.assertFalse(l.valid(test))
