from unittest import TestCase
from math import comb
from fractions import Fraction as F
from .risk import constant,bypass,robust,stress


class Errors(TestCase):
    def test_constant(self):
        for n in range(2,34,2):
            for b in range(n//2):
                wrong = sum(comb(n,k) for k in range(n+1) if abs(k-n//2)>b)
                self.assertEqual(constant(n,b),F(wrong,2**n))

    def test_private_coin(self):
        self.assertEqual(bypass(1024,128,F(1,100))["mass"],"1/75")
        for b in range(8):
            row = bypass(16,b,F(1,50))
            self.assertEqual(F(row["worst"]),F(1,50))
            self.assertEqual(row["minimum"],1)
            self.assertLessEqual(row["achieve"],robust(16,b,.02)["upper"])

    def test_two_error_laws(self):
        r = robust(1024,128,.01)
        self.assertLess(r["upper"],.6)
        self.assertLess(float(constant(1024,128)),.01)
        self.assertLess(robust(8192,1024,0.)["cut"],.01)

    def test_circle(self):
        for n in (4,6,8):
            self.assertLess(stress(n,41+n)["error"],1e-11)
