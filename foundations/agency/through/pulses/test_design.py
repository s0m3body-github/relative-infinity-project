from fractions import Fraction as F
from unittest import TestCase
from .design import enclose, fit, certify


class Timings(TestCase):
    def test_known_peak(self):
        # z - z^2 has its maximum at 1/2.
        a = F(1,4)
        l,u = enclose(a,(1,2),[F(1),F(-1)])
        self.assertEqual(l,0)
        self.assertTrue(F(1,4)<=u<F(1,4)+F(1,10**8))

    def test_one(self):
        a = F(1,4)
        for k in (1,3):
            for eta in (F(1,1000),F(1,2)):
                row = fit((k,),a,eta,128)
                exact = min(F(1,2),(1-a**k)/2+eta)
                self.assertTrue(F(row["lower"])<=exact<=F(row["upper"]))
                self.assertLess(F(row["upper"])-F(row["lower"]),F(1,10**8))

    def test_block_impossible(self):
        with self.assertRaises(ValueError):
            certify((1,),F(1,4),F(1,1000),[{F(1,4):1},{}],[F(1)])
        with self.assertRaises(ValueError):
            certify((1,),F(1,4),F(1,1000),[{F(0):1},{}],[F(0)])
