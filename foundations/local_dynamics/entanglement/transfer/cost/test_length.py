import unittest
from math import sqrt,pi
from . import length as m


class NormCheck(unittest.TestCase):
    def test_isotropic_limit(self):
        mu,u = m.moments(0.,.04)
        self.assertAlmostEqual(mu,.04*sqrt(8/pi))
        self.assertAlmostEqual(u,.04*sqrt(3-8/pi))

    def test_inverse(self):
        for true in (0.,1.e-9,.01,.1,.9):
            std = m.sigma(true,.042)
            mu,u = m.moments(true,std)
            self.assertGreaterEqual(mu,true)
            self.assertAlmostEqual(u,.042,places=9)

    def test_high_contrast(self):
        mu,u = m.moments(.8,.01)
        self.assertAlmostEqual(mu,.800125)
        self.assertAlmostEqual(u,.01,places=5)
