from fractions import Fraction as F
from unittest import TestCase
from .audit import compare, prices, allowed


class Compensation(TestCase):
    def test_blind(self):
        for v in (F(2,5),F(7,10),F(9,10)):
            data = compare(v,v)
            self.assertEqual(data["flags"],[])
            self.assertEqual(data["accuracy"][0],str(v))
            self.assertEqual(data["accuracy"][-1],"1")
            self.assertEqual(data["accuracy"][2],str((1+v*v)/2))
            self.assertEqual(data["separation"],str(1-v))

    def test_signs(self):
        self.assertEqual(allowed(F(2,5),F(-2,5)),(F(0),F(3,5)))
        self.assertEqual(compare(F(0),F(0))["accuracy"][2],"1/2")

    def test_price(self):
        n,k = prices(F(2,5),F(29,50))[:2]
        self.assertGreater(n,k)
        self.assertGreater(k,0)
