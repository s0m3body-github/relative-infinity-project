"""Frozen contrasts for a moving unpolarized two-level emitter."""
import math
import unittest

import numpy as np

from . import flight as f


class MovingEmitter(unittest.TestCase):
    def test_isotropy_and_normalization(self):
        for z in (1, 2):
            x, gap, tau = f.atom(z)
            self.assertTrue(0 < x < 1.e-6)
            self.assertTrue(x < gap < .001)
            self.assertGreater(tau, .05)
            expected = (1-x)*(1-x/2)**3
            for method in ("K", "k"):
                row = f.integrate(z, 0., 0, 0., 32, method)
                for channel in ("moving", "electric", "projected"):
                    self.assertAlmostEqual(row[channel], expected, delta=3.e-13)

    def test_independent_shells_and_reversal(self):
        for b in (.338, .6):
            gamma = 1/math.sqrt(1-b*b)
            rest = f.integrate(1, 0., 3, 0., 64, "K")["moving"]
            a = f.integrate(1, b, 3, 0., 64, "K")
            self.assertAlmostEqual(a["moving"]/rest, 1/gamma, delta=1.e-11)
            self.assertAlmostEqual(a["electric"]/rest, gamma*(1+b*b/3), delta=1.e-11)
            self.assertLess(a["moving"], rest)
            self.assertGreater(a["electric"], rest)
            for h in (1., f.BOHR):
                left = f.integrate(2, b, 3, h, 64, "K")
                right = f.integrate(2, -b, 3, h, 64, "k")
                for channel in ("moving","electric","projected"):
                    self.assertAlmostEqual(left[channel], right[channel], delta=2.e-10)
                self.assertLess(left["defect"], 1.e-11)
                self.assertGreater(right["min_derivative"], 0.)
                np.testing.assert_allclose(left["mean_k"], -np.array(right["mean_k"]), atol=1.e-10)

    def test_beam_and_original_inputs(self):
        rows = f.counts()
        self.assertEqual(len(rows), 15)
        self.assertEqual([k for k,v in rows.items() if not v["beat"]["moving"]["pass"]], ["T22/6B"])
        self.assertTrue(all(v["setting"]["moving"]["pass"] for v in rows.values()))

    def test_root_scope(self):
        for b in (.64, 1., -1.):
            with self.assertRaises(ValueError):
                f.integrate(1, b, 0, 0., 16, "K")
        with self.assertRaises(ValueError):
            f.integrate(2, .338, 0, 3*f.BOHR, 16, "K")
