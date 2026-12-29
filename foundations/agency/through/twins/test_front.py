from unittest import TestCase
from math import sqrt
from .front import root, lower, line, channels, biased, quantum_scan, leakage


class Boundary(TestCase):
    def test_tangent(self):
        p = root()
        self.assertAlmostEqual(16*p*(1-p)**3,1)
        self.assertAlmostEqual(lower(1-4*p),line(1-4*p))
        self.assertEqual(lower(0),0)
        self.assertEqual(lower(1),1)
        self.assertLess(lower(.2),line(.2))

    def test_grids(self):
        for i in (0,15,16,23):
            self.assertFalse(channels(i,4)["flags"])
        for i in (0,8,16):
            self.assertFalse(biased(i)["flags"])
            self.assertFalse(quantum_scan(i)["flags"])

    def test_leakage(self):
        z = leakage(.5)
        self.assertAlmostEqual(z["S"],sqrt(8))
        self.assertAlmostEqual(z["shadow"],0)
        self.assertAlmostEqual(z["tv"],sqrt(8)/8)
        self.assertAlmostEqual(z["info"],0)
