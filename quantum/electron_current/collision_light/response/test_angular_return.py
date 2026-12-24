"""Hydrogenic angular-tail and finite-time impulse-pair checks."""

import unittest
from flint import arb, ctx
from . import angular_return as ar


class AngularReturn(unittest.TestCase):
    def test_exact_s_wave_mass_and_positive_tail(self):
        with ctx.workprec(176):
            # For a transfer q^2=4, half the integral of [1+2(1-x)]^-2 is 1/5.
            p = ar.tails(arb(4), 16)
            self.assertTrue((5 * p[0]).contains(4))
            self.assertTrue(all(u > v and v > 0 for u, v in zip(p, p[1:])))
            self.assertTrue(all(t == 0 for t in ar.tails(arb(0), 16)))

    def test_bounded_inverse_kick_at_a_nonzero_time(self):
        with ctx.workprec(176):
            q2 = arb(4)
            p = ar.tails(q2, 3)[3]
            t, dp = ar.return_bound(q2, p)
            moment = q2 / 3 + q2**2 / 4
            self.assertGreater(t, 0)
            self.assertGreater(dp, 0)
            self.assertTrue(
                ((1 - t * t * moment / 2) ** 2 - (1 - p) ** 2 - dp).contains(0)
            )
            self.assertTrue(2 * p - p**2 > dp)
