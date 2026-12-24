"""Finite shell weights and the old center controls."""

import unittest
import numpy as np
from . import finite_geometry as fg


class Area(unittest.TestCase):
    def test_long_face_has_more_area(self):
        old = [(0, 0.0), (1, -0.5), (1, 0.5)]
        g = fg.envelope(old)
        self.assertEqual(g.shape, (3, 3))
        np.testing.assert_array_equal(g.sum(axis=0), 1.0)
        np.testing.assert_allclose(sorted(g[2]), [0.0, 0.5, 0.9], atol=2e-15, rtol=0.0)
        np.testing.assert_allclose(
            fg.reweight(old, np.array([[0.0], [0.5], [0.5]]), 2)[:, 0], [0.0, 0.1, 0.9]
        )

    def test_contain_original_quadrature(self):
        old, g = fg.tj.joint.original()
        np.testing.assert_allclose(fg.reweight(old, g, 0), g, rtol=0.0, atol=2.0e-15)
        limits = fg.envelope(old)
        for i, j in enumerate(fg.opposite(old)):
            if old[i][-1] <= 0:
                continue
            for d in (0.0, 0.25, 1.0, 1.5, 2.0):
                x = fg.reweight(old, g, d)
                take = x[i] + x[j] > 0
                p = x[i, take] / (x[i, take] + x[j, take])
                self.assertGreaterEqual(p.min(), 0.5 - 2.0e-15)
                self.assertLessEqual(p.max(), max(limits[i]) + 2.0e-15)
