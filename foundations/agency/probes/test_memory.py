from fractions import Fraction as F
import unittest

from .memory import scores, compress, as_channel
from .station import BASE, returns


class Memory(unittest.TestCase):
    def test_constant(self):
        for name in "EDMU":
            b = F(7,8)
            row = returns(b,"D")
            self.assertEqual(as_channel(b,row,name*3),
                             tuple((x*BASE,y*BASE) for x,y in returns(b,name)))
            self.assertEqual(compress(row,(0,0,0)), ((BASE,BASE),))

    def test_equivalence(self):
        x = scores(F(1,2),False)
        self.assertEqual(x["selector"]["full"],F(9893745,4966055936))
        self.assertEqual(x["selector"]["bit"],x["selector"]["full"])

    def test_two_gates(self):
        for b in (F(3,4),F(7,8)):
            z = scores(b,False)
            self.assertLess(z["fixed"]["full"],z["selector"]["open"])
