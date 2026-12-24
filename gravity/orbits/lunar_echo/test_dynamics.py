"""Numerical checks in the astronomy reproduction environment."""

import unittest

import numpy as np

from . import dynamics as d


class ShapeForceTests(unittest.TestCase):
    def test_degree_three_force_is_even_under_endpoint_reversal(self):
        n = np.array([3.0, 4.0, 12.0]) / 13
        for ell in (3, 4):
            c, s = (
                [0.07, -0.04, 0.018, -0.015, 0.009][: ell + 1],
                [0, 0.02, -0.01, 0.003, 0.008][: ell + 1],
            )
            potential, grad = d.harmonics(ell, n, c, s)
            _, other = d.harmonics(ell, -n, c, s)
            np.testing.assert_allclose(other, (-1) ** (ell + 1) * grad, atol=1e-14)

            # Gradient in Cartesian space of the homogeneous external potential.
            def U(x, ell=ell, c=c, s=s):
                r = np.linalg.norm(x)
                return d.harmonics(ell, x / r, c, s)[0] / r ** (ell + 1)

            for i, axis in enumerate(np.eye(3)):
                eps = 1e-6
                self.assertAlmostEqual(
                    (U(n + eps * axis) - U(n - eps * axis)) / (2 * eps),
                    grad[i],
                    places=8,
                )
            self.assertAlmostEqual(n @ grad, -(ell + 1) * potential)

    def test_zonal_force_on_the_pole(self):
        for ell in (3, 4):
            _, a = d.harmonics(
                ell, np.array([0.0, 0.0, 1.0]), [-1] + [0] * ell, [0] * (ell + 1)
            )
            np.testing.assert_allclose(a, [0, 0, ell + 1])
