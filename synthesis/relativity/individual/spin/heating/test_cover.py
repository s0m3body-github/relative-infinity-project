"""Adversarial tests for the equal-rate heat test."""

from fractions import Fraction as F
import unittest
import numpy as np
from . import cover as c
from .energy import I, U, r


class Cover(unittest.TestCase):
    def test_equal_rate_forces_both_stars_in_this_example(self):
        scale = U // 64
        p = 60 * scale
        # F >= 4/64. A primary ceiling 3/64 leaves at least 1/64.
        need = c.required(p, 10 * U, 9 * U)
        self.assertEqual(need, 4 * scale)
        self.assertEqual(
            c.lower(need, 3 * scale, 2 * scale), (4 * U // 5, 2 * U // 3, U // 2)
        )
        self.assertEqual(c.lower(need, 5 * scale, 2 * scale)[2], 0)
        self.assertGreater(c.required(p, 8 * U, 9 * U), need)

    def test_projected_orbit_and_power(self):
        for state in c.PAIR:
            x, y, a, h, i = state
            G, K, fac, alpha = c.orbit(I(F(x)), I(F(y)))
            ref, p, f, k = r.vector(np.array([state]), "577")
            self.assertLessEqual(float(G.low) - 1.0e-10, -ref[0])
            self.assertGreaterEqual(float(G.high) + 1.0e-10, -ref[0])
            self.assertTrue(float(K.low) - 1.0e-9 < k[0] < float(K.high) + 1.0e-9)
            self.assertAlmostEqual(
                float((fac * (I(F(a)) * F(a) / F(y) + I(F(h)) * F(h) / F(x))).high),
                f[0],
                places=11,
            )
            one = c.endpoint(0, F(x), F(a))
            two = c.endpoint(1, F(y), F(h))
            top = c.power(
                alpha,
                c.segment(one, one, c.moment(0)),
                c.segment(two, two, c.moment(1)),
            )
            actual = r.c.survey_point(
                r.P, state[:2], state[2:4], 0, 0.25, "spectrum", r.c.orbits.ECLIPSE
            )
            self.assertAlmostEqual(top / U, actual["power"], places=11)

    def test_interpolation_controls_all_components(self):
        for j in (0, 1):
            box = c.r.BOX
            mass, dm = map(lambda x: F(str(x)), box[j])
            a, da = map(lambda x: F(str(x)), box[j + 2])
            lo = c.endpoint(j, mass + dm, a - da)
            hi = c.endpoint(j, mass - dm, a + da)
            mid = c.endpoint(j, mass, a)
            e = c.padding(lo, hi, c.moment(j))
            for k in (2, 3):
                x = (mid[0] - lo[0]) / (hi[0] - lo[0])
                self.assertLessEqual(
                    abs(mid[k] - (1 - x) * lo[k] - x * hi[k]), e + 1.0e-12 * U
                )

    def test_one_spin_fraction_is_recovered(self):
        for state in c.PAIR:
            G, p, f, _ = r.vector(np.array([state]), "577")
            for z in (0.0, 0.5, 1.0):
                out = r.c.survey_point(
                    r.P, state[:2], state[2:4], z, 0.25, "spectrum", r.c.orbits.ECLIPSE
                )
                self.assertAlmostEqual(
                    G[0] / (1 - z * f[0]), out["reference"], places=10
                )
                self.assertAlmostEqual(
                    out["reference"] * out["power"], out["rate"], places=10
                )
