"""One causal relaxation with a spin-specific direct path."""

import unittest
import numpy as np
from . import approach_pole as p


class Pole(unittest.TestCase):
    def test_equal_at_anchor(self):
        for v in ([0.0, 0.01, 0.1, -0.4, 0.07, 0.07], [-0.5, 0.4, 0.1, -0.2, 0.3, 0.2]):
            np.testing.assert_allclose(p.gains(54.4, v), np.ones(2))
            np.testing.assert_allclose(
                p.gains(1.0e12, v),
                np.array(v[2:4]) + 1j * np.array(v[4:6]),
                rtol=0,
                atol=2e-12,
            )

    def test_positive_width_and_retarded_sign(self):
        for width in (0, -0.1):
            with self.assertRaises(ValueError):
                p.gains(54.4, [0.0, width, 0, 0, 0, 0])
        np.testing.assert_allclose(
            p.gains(54.0, [0.0, 0.4, 0, 0, 0, 0]), np.full(2, 0.5 - 0.5j)
        )

    def test_derivative(self):
        v = np.array([0.13, 0.37, 0.1, -0.2, 0.3, 0.2])
        jac = p.gradient(16.5, v)
        for i, k in enumerate(np.eye(6) * 1e-6):
            np.testing.assert_allclose(
                jac[:, i],
                (p.gains(16.5, v + k) - p.gains(16.5, v - k)) / 2.0e-6,
                atol=2e-10,
                rtol=0,
            )

    def test_transit_term_only_scales_prompt_amplitude(self):
        v = np.array([0.13, 0.37, 0.1, -0.2, 0.3, 0.2])
        for power in (0.5, 1.0):
            for e in (16.5, 50.0, 54.4, 100.0):
                scale = (16.5 / e) ** power
                np.testing.assert_allclose(
                    p.gains(e, v, power), p.gains(e, np.r_[v[:2], v[2:] * scale])
                )
                jac = p.gradient(e, v, power)
                for i, k in enumerate(np.eye(6) * 1e-6):
                    np.testing.assert_allclose(
                        jac[:, i],
                        (p.gains(e, v + k, power) - p.gains(e, v - k, power)) / 2.0e-6,
                        atol=2e-10,
                        rtol=0,
                    )

    def test_population_is_a_convex_interpolation(self):
        z = np.array([0.04 - 0.25j, -0.1 + 0.08j])
        for power in (0.0, 0.5, 1.0):
            for width in (0.2, 0.4, 0.8):
                law = p.Occupation(z, power, width)
                np.testing.assert_allclose(law(16.5), z)
                np.testing.assert_allclose(law(54.4), np.ones(2))
                e = 54.4 - width
                np.testing.assert_allclose(
                    law(e), 0.5 * (1 + law.prompt * (16.5 / e) ** power)
                )
                self.assertLessEqual(max(abs(law(54.51))), 1.0)
        with self.assertRaises(ValueError):
            p.Occupation(z, 0.5, -0.4)
