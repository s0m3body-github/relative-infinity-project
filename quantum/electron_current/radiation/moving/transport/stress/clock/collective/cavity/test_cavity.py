"""Geometric zeros, hidden channels and the cost of the second harmonic."""
import unittest
import numpy as np
from . import cavity as c


class Geometry(unittest.TestCase):
    def test_translation(self):
        for a in c.RADII:
            r, w = c.rule(a, 96)
            g, h, h2 = c.shape(a, r)
            self.assertAlmostEqual(w@g, 1.)
            self.assertAlmostEqual(w@(r*h), 0.)
            self.assertAlmostEqual(w@(r*h2), 0.)
            self.assertAlmostEqual(w@(r**2*h), 1.)
            self.assertAlmostEqual(w@(r**3*h2), 2.)
            for k in (0., .41, 1.1):
                self.assertAlmostEqual(w@(r*h*np.sinc(k*r/np.pi)), w@(g*c.gradient(k, r)), places=12)

    def test_zero_and_leakage(self):
        for variant in c.VARIANTS:
            row = c.trial("local", variant, 1, 8, 96)
            self.assertFalse(row["flags"])
            self.assertLess(row["root"], .6)
            self.assertLess(row["radiation"]["center"]["power"], 1e-22)
            self.assertGreater(row["harmonic"]["floor"], 0.)
        small = c.trial("internal", "free", 0, 6, 96)
        self.assertGreater(small["radiation"]["center"]["power"], 1e-12)

    def test_static(self):
        u = c.solution(8, np.array([1., 2., 12., 30.]), 0., 0.)
        self.assertAlmostEqual(u[0], u[1]/2)
        self.assertLess(abs(u[3]), 1e-13)
        self.assertLess(u[0].real, 0.)
