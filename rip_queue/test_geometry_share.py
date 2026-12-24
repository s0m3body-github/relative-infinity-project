"""A common boundary probability must work across all launch patterns."""

import unittest
import numpy as np
from . import geometry_share as g


class Shared(unittest.TestCase):
    def test_intervals(self):
        a, b = np.array([[[1.0, 1.0]], [[4.0, 1.0]]]), np.array(
            [[[2.0, 2.0]], [[5.0, 3.0]]]
        )
        self.assertTrue(np.allclose(g.interpolate(a, b, 0.2), 0.8 * a + 0.2 * b))
        self.assertTrue(
            np.allclose(
                g.interpolate(a, b, 0.2),
                0.5 * (g.interpolate(a, b, 0.1) + g.interpolate(a, b, 0.3)),
            )
        )
        with self.assertRaises(ValueError):
            g.interpolate(a, b, 1.1)

    def test_map(self):
        z = g.expand([(23, 0.4), (28, 0.6)], 0.1)
        self.assertAlmostEqual(sum(w for _, w in z), 1)
        self.assertAlmostEqual(sum(w for k, w in z if k >= 8 * 61440), 0.1)
