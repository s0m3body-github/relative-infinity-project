from math import sqrt
from unittest import TestCase
from .spin import interval,feasible,construct,scan,rotations


class Pairs(TestCase):
    def test_incompatible(self):
        self.assertFalse(feasible((1,1,1,-1)))
        lo,hi = interval((1,1,1,-1))
        self.assertGreater(lo,hi)

    def test_optimum(self):
        E = [v/sqrt(2) for v in (1,1,1,-1)]
        for t in interval(E):
            self.assertAlmostEqual(t,.5)
            self.assertLess(construct(E,t),1e-7)

    def test_degenerate(self):
        for t in (0,1):
            self.assertLess(construct((0,0,0,0),t),1e-12)

    def test_angles(self):
        for i in (0,4,8):
            self.assertFalse(scan(i,4)["flags"])
            self.assertFalse(rotations(i,8)["flags"])
