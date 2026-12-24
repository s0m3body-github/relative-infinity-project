"""Exact shape, derivative, energy and omitted-potential controls."""
from .test_moment_link import Moments
from . import moment_tangent as c
import unittest


class Tangent(unittest.TestCase):
    def test_broad(self):
        for kind in ("bare","full","omit"):
            p = c.trial("X_"+kind+"_short")
            for key in c.m.PROBES:
                self.assertAlmostEqual(p[key]["clock"],p[key]["moment"],delta=1.e-7)
            if kind=="bare":
                self.assertAlmostEqual(p["curvature"]["clock"],c.m.bare(.4)[1],delta=1.e-7)
            if kind=="full":
                self.assertAlmostEqual(p["uniform"]["clock"],1.,delta=1.e-7)

    def test_constant(self):
        # d(EB)/dE alone cannot see the integration constant.
        E = 1.4
        B = lambda x: 2+3/x
        self.assertAlmostEqual(B(E)-3/E,2.)
        self.assertNotEqual(B(E),B(E+1))
