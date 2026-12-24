"""Prescribed linear experiment controls independent of the inferred branch."""
import unittest
from . import clock_digits as d


class Digits(unittest.TestCase):
    def test_endpoint_degrees(self):
        with d.context(52):
            a = d.angle("A")
            q,m = d.coefficients(d.D(1),*d.cs(a),*d.cs(a/2),d.D(".01"))
            self.assertEqual((len(q),len(m)),(10,9))

    def test_exact_matching(self):
        with d.context(58):
            self.assertLess(abs(d.K(d.angle("C"))-d.K(d.angle("A"))),d.D("1e-48"))
            self.assertGreater(abs(d.K(d.angle("D"))-d.K(d.angle("A"))),d.D("1e-12"))

    def test_geometry_sign(self):
        with d.context(52):
            k = d.D(".1")
            self.assertAlmostEqual(float(d.static(d.angle("B"),k)-d.static(d.angle("A"),k)),
                                   -.004508816,delta=6e-10)

    def test_null(self):
        with d.context(48):
            k = d.D(".05")
            self.assertLess(abs(d.shoot(d.angle("A"),k,k,35,78)-1),d.D("1e-12"))

    def test_interpolation(self):
        with d.context(50):
            x = [d.D(i)/100 for i in (1,2,3)]
            p = d.interpolate(x,[1+2*z+3*z*z for z in x])
            self.assertEqual(p,[1,2,3])
