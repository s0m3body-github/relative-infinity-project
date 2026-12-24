"""Singular unknown path direction cannot create or discard probability."""

import unittest
import numpy as np
from . import two_geometry as geo


class Geometry(unittest.TestCase):
    def test_pairing_only_within_same_law(self):
        old = [(0, -0.2), (1, -0.2), (0, 0.2), (1, 0.2), (1, 0.0)]
        g = geo.mirrors(old, 0.4)
        np.testing.assert_array_equal(g.sum(axis=0), 1.0)
        self.assertEqual(g.shape, (5, 5))
        self.assertEqual(sorted(g[0]), [0.0, 0.0, 0.0, 0.3, 0.7])
        for v in g.T:
            if v[0] or v[2]:
                self.assertAlmostEqual(v[0] + v[2], 1.0)
        with self.assertRaises(ValueError):
            geo.mirrors(old[1:], 0.0)

    def test_bias_and_symmetry(self):
        old = [(4, 0.3), (4, -0.3), (2, 0.0)]
        np.testing.assert_array_equal(
            geo.mirrors(old, 0.0), np.array([[0.5, 0.0], [0.5, 0.0], [0.0, 1.0]])
        )
        g = geo.mirrors(old, 1.0, direction=1)
        self.assertEqual(g[1].sum(), 0.0)
        self.assertEqual(g[0].sum(), 1.0)
        self.assertEqual(geo.asymmetry(old, [0.45, 0.25, 0.3]), 0.2)

    def test_unpaired_minimum_from_hidden_column(self):
        # The balanced mode supplies 1 per unit weight. Need 2 even at s=.75.
        t = geo.price(
            ["supply"],
            np.array([[1.0, 2.0, 4.0]]),
            np.array([-8.0 / 3]),
            np.array([0.0, 1.0, 1.0]),
            [0, 1],
        )
        self.assertAlmostEqual(t["estimate"], 1.0 / 3)
        self.assertAlmostEqual(t["scale"], 0.75)
