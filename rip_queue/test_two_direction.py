"""One-sided preferences include equal weights and all centered paths."""

import unittest
import numpy as np
from . import two_direction as td


class Direction(unittest.TestCase):
    def test_endpoints(self):
        old = [(0, 0), (1, -0.5), (1, 0.5), (2, 1.0), (2, -1.0)]
        for sign in (-1, 1):
            g = td.one_way(old, sign)
            self.assertEqual(g.shape, (5, 5))
            np.testing.assert_array_equal(g.sum(axis=0), 1.0)
            for i, j in [(2, 1), (3, 4)]:
                self.assertEqual(sorted(sign * (g[i] - g[j])), [0, 0, 0, 0, 1])
                self.assertEqual(max(np.minimum(g[i], g[j])), 0.5)
            self.assertEqual(max(g[0]), 1.0)
        with self.assertRaises(ValueError):
            td.one_way(old, 0)
