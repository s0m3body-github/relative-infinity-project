from fractions import Fraction as F
import unittest

from .log import verify, flips, assay
from .station import returns


class PulseLog(unittest.TestCase):
    def test_flip(self):
        for b in (F(0),F(1,2),F(1)):
            self.assertTrue(verify(b))
            s,x,y = returns(b,"E")
            self.assertEqual(flips(b,1),(s,y,x))

    def test_two_debits(self):
        z = assay(F(3,4),False)
        self.assertEqual(z["both"]["exact"],z["both"]["full"])
        self.assertLessEqual(z["fixed"]["exact"],z["fixed"]["label"])
