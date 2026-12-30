"""An analytic signal claim and adversarial checks against all ternary tables."""
from fractions import Fraction
import unittest
import numpy as np
from . import flags as f, loss, tolerance


class Flags(unittest.TestCase):
    def test_strict_recovery(self):
        # Rational brackets for sqrt(2), independent of the optimizer.
        e, v = Fraction(99, 100), Fraction(9, 10)
        lo, hi = Fraction(141421, 100000), Fraction(141422, 100000)
        self.assertTrue(lo**2 < 2 < hi**2)
        self.assertLess(v*(2+hi)*(e**2+e**3), 6)
        self.assertGreater(v*(4+2*lo)*e**3, 6*e**2+8*e**2*(1-e))
        self.assertGreater(f.floor(.9, [.99]*4), 0)
        self.assertEqual(f.floor(.9, [.98]*4), 0)

    def test_known_answers(self):
        for v in (.7, .8, .9, 1):
            self.assertAlmostEqual(f.floor(v, [1]*4), tolerance.bounds(v, 0, 0, 0)[0])
        for b in (0., .5, .61, .75, .99, 1.):
            self.assertEqual(f.floor(1., [1, b, min(1., 1.5-b), 1]), 0)

    def test_constructed_marginals(self):
        for rates in ([1]*4, [.9]*4, [0, 1, 1, 1], [.2, .8, .2, .8],
                      [.999, .97, .98, .83], [1, .95, .95, .999],
                      [1, .90, .60, .98], [.99, 0, 1, .955]):
            for v in (0., .8, .99, 1.):
                with self.subTest(v=v, rates=rates):
                    self.assertLess(f.check(v, rates, solve=False)["error"], 1e-10)

    def test_exact_conditional_locality(self):
        # The LP does not impose the proposed witness or any fair-loss assumptions.
        for rates in ([1, 1, 1, 1], [.99]*4, [.975, .88, .97, .999]):
            with self.subTest(rates=rates):
                self.assertLess(f.check(.97, rates)["error"], 1e-7)

    def test_reject_bad_inputs(self):
        for v, rates in ((1.01, [1]*4), (.5, [1, 1, -1, 0]), (1, [1]*3)):
            with self.assertRaises(ValueError):
                f.floor(v, rates)

    def test_wrong_arms_do_not_count(self):
        # The two unobserved late outcomes never enter the statistic together.
        p = loss.erased(loss.source(1/3), [.92, .75, .75, .99])
        q = loss.guess(loss.source(1/3), [.92, .75, .75, .99])
        self.assertAlmostEqual(f.witness(p, "B"), f.witness(q, "B"))
        self.assertLessEqual(f.witness(p, "C"), 1e-12)
