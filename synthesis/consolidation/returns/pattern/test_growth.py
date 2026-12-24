"""Analytical bounds and experimental conventions before any field outcomes."""
import unittest
from fractions import Fraction as F
import numpy as np
from . import growth_forecast as g


class Growth(unittest.TestCase):
    def test_linear_ceiling(self):
        # pi < 22/7 and sqrt(2) < 1.415 suffice.
        self.assertLess(2*F("1.415")/3*F(22,7)/298, F(1,100))
        self.assertEqual((149-1).bit_length(), 8)

    def test_geometry(self):
        self.assertEqual(len(set(g.MASKS)),20)
        self.assertFalse(any(i%8==0 for i in g.MASKS))
        for t in g.TIMES:
            self.assertTrue(all(t+abs(x)+12 <= 1.5*t+12 for x in g.positions(t)))

    def test_window(self):
        from .visibility import aperture
        m = dict(Q=.95,velocity=.065)
        self.assertAlmostEqual(g.amount(m, 65., 1000), aperture(.95,.065,12.))
        self.assertAlmostEqual(g.amount(m, 59., 1000), g.amount(m,71.,1000))
        self.assertLess(g.amount(m, 0., 1000), .001)

    def test_three_laws(self):
        for b in (.25, .375, .5):
            m = dict(Q=4*np.pi/6, velocity=b)
            self.assertGreater(g.amount(m, b*100+6, 100)/m["Q"], .994)
            self.assertLess(g.amount(m, b*100+18, 100)/m["Q"], .006)
        for t in (200, 400, 800, 1600, 3200, 6400, 1_000_000_000):
            result = g.bounds(t)
            for pair in result.values():
                self.assertLessEqual(*pair)
