"""Aperture transport and reproduced detector controls."""

import unittest
from flint import arb, arb_poly, ctx
from . import radial_aperture as a


class Aperture(unittest.TestCase):
    def test_ring(self):
        with ctx.workprec(192):
            c = arb("0.8")
            h = arb("0.1")
            v = arb("0.005")
            p = a.rings(c, h, v, 6)
            self.assertTrue(p[0](1).contains(1))
            self.assertTrue(p[1](1).contains(arb("-0.04")))
            self.assertTrue((p[2](1) - p[1](1) ** 2).contains(arb("0.17955")))
            self.assertTrue(p[5](0).contains(0))

    def test_polynomial_range(self):
        with ctx.workprec(128):
            y = arb_poly([1, 1, -1])
            z = arb_poly([2])
            lo, hi = a.range_ratio(y, z)
            self.assertLessEqual(lo, 0.5)
            self.assertGreaterEqual(hi, 0.625)
            self.assertLess(hi, 0.626)
            with self.assertRaises(ArithmeticError):
                a.range_ratio(y, arb_poly([1, -2]))

    def test_cap(self):
        self.assertAlmostEqual(float(2 * arb.pi() * a.CAP()), 0.004, places=13)

    def test_control(self):
        r = a.study("H", 4, 40)
        self.assertLess(r["point_error"], 1.0e-10)
        self.assertAlmostEqual(r["center"], 0.47205204436700465, places=10)
        self.assertLess(max(r["errors"]), 1.0e-12)
        self.assertLess(r["independent"], 1.0e-10)
