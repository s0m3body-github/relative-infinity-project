from fractions import Fraction as F
from unittest import TestCase
from .hidden import limits,ball,direct,entropy_edge,packing


class Blind(TestCase):
    def test_endpoints(self):
        for n in (3,5,7):
            self.assertEqual(limits(n,0)[0],F(1,2**n))
            self.assertAlmostEqual(float(limits(n,(n-1)//2)[0]),.5)
            self.assertEqual(packing(n,n-1),2)

    def test_ball(self):
        for n in (3,6,9):
            b = 1
            r = ball(n,b)
            self.assertAlmostEqual(r["joint"],(n+1)/2**n)
            self.assertLess(direct(n,b)["error"],1e-12)

    def test_hidden(self):
        for b in (0,1,2):
            cap,rank = limits(12,b)
            self.assertGreaterEqual(float(cap)+1e-12,ball(12,b)["joint"])
            self.assertGreaterEqual(entropy_edge(12,b)+1e-10,ball(12,b)["edge"])
            self.assertGreaterEqual(rank,2)
