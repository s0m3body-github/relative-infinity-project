"""Finite spatial laws must come from the launch profile and preserve total flux."""

import unittest
import numpy as np
from . import geometry_paths as gp


class Paths(unittest.TestCase):
    def test_profile(self):
        for i in [10, 203, 208, 302, 318]:
            shape = gp.rp.SHAPES[i]
            x, w = gp.packet(shape, 12)
            self.assertAlmostEqual(w.sum(), 1)
            self.assertAlmostEqual(w @ x, 0)
            self.assertTrue(np.all(w >= 0))
            self.assertTrue(np.all(shape.radius + x > 0))
            if not shape.neighbor:
                self.assertAlmostEqual(w @ x**2, 1 / 11)
            for order in (2, 3, 5):
                r, q = gp.boundary(shape, order)
                self.assertTrue(np.all(q > 0))
                for k in range(2 * order):
                    self.assertAlmostEqual(w @ x**k, q @ r**k, places=10)
        # Opposite adjacent profiles suppress the common middle.
        self.assertGreater(
            gp.variance(gp.rp.SHAPES[303]), gp.variance(gp.rp.SHAPES[203])
        )

    def test_lengths(self):
        x, w = gp.plan(gp.rp.SHAPES[203])
        self.assertEqual(len(w), len(gp.FAMILIES))
        np.testing.assert_allclose(w.sum(axis=1), 1.0, atol=1e-13)
        self.assertTrue(np.all(x > -1))
        self.assertTrue(np.all(w >= 0))
        np.testing.assert_allclose(w @ x, 0.0, atol=1e-13)
        self.assertEqual(np.count_nonzero(w[0]), 1)
        self.assertEqual(np.count_nonzero(w[1]), 3)
        self.assertAlmostEqual((w[1] @ x**2), 0.5 / 256**2)

    def test_panel(self):
        self.assertEqual(len(gp.labels()), 35)
        self.assertEqual(sum(e == 54 for e, n, i in gp.labels()), 4)
        self.assertEqual(len(set(gp.labels())), 35)
