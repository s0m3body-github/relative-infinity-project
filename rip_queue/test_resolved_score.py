"""Count and envelope tests for the channel-resolved comparison."""

import unittest
import numpy as np
from . import resolved_score as rs


class Results(unittest.TestCase):
    def test_pooled_quantities(self):
        a = np.array([[1.0, 2.0], [10.0, 5.0]])
        b = np.array([[9.0, 10.0], [36.0, 9.0]])
        c = rs.fold(a, b, b)
        np.testing.assert_allclose(c, [[7, 8], [29.5, 8]])
        with self.assertRaises(ValueError):
            rs.fold(a, b, -10 * b)

    def test_bound(self):
        a = np.ones((3, 2, 106, 2))
        a[:, 0, 96, 0] = [0.1, 0.5, 0.3]
        a[:, 1, 54, 0] = rs.km.ROWS[54]["lower"] + np.array([0.1, -0.3, -0.1])
        ids = np.array([5, 12, 16])
        z = rs.upper(a, ids, 34, [[36, 54, "lower"]])
        self.assertAlmostEqual(z["upper"], 0.2)
        self.assertTrue(all(i in ids for i, w in z["weights"]))
        with self.assertRaises(ValueError):
            rs.upper(a, ids, 34, [[36, 54, "missing"]])
