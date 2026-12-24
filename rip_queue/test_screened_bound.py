import unittest
from itertools import product
import numpy as np
from scipy.integrate import quad
from scipy.special import spherical_jn
from . import screened_bound as bound


class Screened(unittest.TestCase):
    def test_charge_outside_radius_for_both_exits(self):
        for a, r in product((1, 2), (0.1, 2.0, 5.0, 12.0)):

            def integrand(u):
                weight = (u * (2 - u)) ** 2 / 8 if a == 1 else u**4 / 24
                return weight * np.exp(-u) * (1 - r / u)

            self.assertAlmostEqual(
                bound.screen(a, r),
                quad(integrand, r, np.inf, epsabs=1e-14)[0],
                places=12,
            )

    def test_screened_phase_against_adaptive_integral(self):
        for a, l in product((1, 2), (0, 1, 6, 21, 75)):
            k = 1.806
            expected = quad(
                lambda u: 2 * k * u * bound.screen(a, u) * spherical_jn(l, k * u) ** 2,
                0,
                100,
                epsabs=1e-13,
                epsrel=1e-13,
                limit=500,
            )[0]
            self.assertAlmostEqual(bound.phase(a, l, k, 256), expected, places=11)

    def test_circle_support_and_endpoint_saturation(self):
        rng = np.random.default_rng(1326)
        coef = np.array([0.5 - 0.03j, 0.17j, -1.2, 0.01 - 0.1j])
        base = 1 + 2j
        radii = np.array([0.0, 0.04, 0.7, 1.9])
        maximum = bound.arc_bound(base, coef, radii, 256)
        values = (
            base
            + (np.exp(1j * rng.uniform(-radii, radii, (5000, len(coef)))) - 1) @ coef
        )
        self.assertLessEqual(max(abs(values)), maximum)
        whole = bound.arc_bound(base, coef, 2 * np.pi * np.ones(len(coef)), 256)
        self.assertGreaterEqual(whole, abs(base - coef.sum()) + sum(abs(coef)) - 1e-13)
        self.assertLess(whole, abs(base - coef.sum()) + sum(abs(coef)) + 0.002)
        with self.assertRaises(ValueError):
            bound.arc_bound(base, coef, -radii, 256)
