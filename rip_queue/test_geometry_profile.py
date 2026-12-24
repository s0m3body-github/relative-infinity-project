"""Resampling the physical packet retains its width and the zero-span limit."""

import unittest
import numpy as np
from . import geometry_profile as g


class Profile(unittest.TestCase):
    def test_nodes(self):
        shape = g.gp.rp.SHAPES[203]
        x, w = g.modes(shape, 24)
        np.testing.assert_allclose(w.sum(axis=1), 1.0, atol=1e-14)
        np.testing.assert_allclose(w @ x, 0.0, atol=1e-14)
        self.assertTrue(np.all(x > -1.0))
        variances = (w @ x**2) * shape.radius**2
        expected = g.gp.variance(shape)
        np.testing.assert_allclose(
            variances[:3],
            expected * np.square([1 / g.gp.C, 2 / g.gp.C, 1.0]),
            atol=1e-12,
        )
        self.assertAlmostEqual(variances[-1], 0.0)
        self.assertEqual(len(w), len(g.FAMILIES))

    def test_support(self):
        items = g.frozen()
        self.assertEqual(len(items), 34)
        self.assertAlmostEqual(sum(items.values()), 1.0)
        self.assertAlmostEqual(items[39072], 0.05222542770951)
