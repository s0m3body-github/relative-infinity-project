"""Cross-check a fast placement integral against direct volume quadrature."""

import unittest
import numpy as np
from . import continuous_bragg as c


class ContinuousTiming(unittest.TestCase):
    def test_nodes_interpolate_cubics(self):
        z = np.array([-0.090001, -0.003, -0.321, 0.00018])
        ids, weights = c.stencil(z)
        for k in range(4):
            np.testing.assert_allclose(
                np.sum((c.X[ids] ** k) * weights, axis=0), z**k, atol=2e-15
            )

    def test_shared_coordinates_against_direct_quadrature(self):
        paths = c.bp.flight(0.0005, c.N)
        base = c.bp.separation("pre-brake", 2)
        co = c.point(paths, base, c.kernel())
        for i, channel in enumerate(("upper", "wide")):
            a, b = paths[0][1 - i] + c.H
            ref, _ = c.ph.placement_prefixes(
                c.N, c.SPATIAL, c.H, channel, samples=(paths[1], a, b, base)
            )
            np.testing.assert_allclose(co[i], ref[:, -1], rtol=0, atol=2e-8)

    def test_timing_rectangle_error_and_weight_sign(self):
        self.assertTrue(min(c.curvature()) > 0)
        self.assertAlmostEqual(c.clearance(), 0.063)
        for dt in (0.0, 0.001, 0.003):
            positions, w, sep = c.bp.flight(dt, c.N)
            self.assertLessEqual(np.max(positions[0, 0]), 1e-14)
            self.assertAlmostEqual(sum(w), 2 * c.phase.T)
