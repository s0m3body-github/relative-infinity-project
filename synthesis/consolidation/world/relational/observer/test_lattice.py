import unittest

from . import lattice as a


class Lattice(unittest.TestCase):
    def test_scale(self):
        self.assertAlmostEqual(a.RATE/1.5,a.pi/20)
        self.assertAlmostEqual(a.RATE/(a.pi/9),27/40)

    def test_nominal(self):
        for r in (0,127,204,310,352):
            self.assertFalse(a.nominal(r)["flags"])

    def test_exclusion(self):
        self.assertGreater(20-(18+1+.35),a.WIDTH)
        self.assertGreater(2-1+.15,a.WIDTH)
        for k,w in enumerate((181,181,181,181,181,181,181,8,0)):
            self.assertEqual(a.card(k)["new"],w)
