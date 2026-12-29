from fractions import Fraction as F
import unittest

from .budget import examine, peak_interval
from ..aspect.model import measure


class Budget(unittest.TestCase):
    def test_strict_order_effect(self):
        x = examine((2,0,1,1))
        self.assertEqual(x[:2],(F(3,2),F(17,12)))
        self.assertEqual(x[2],F(5,4))

    def test_binary_limit(self):
        for a in range(9):
            old = measure(F(a,8),1,"loop")["openness"]
            self.assertEqual(examine((a,0,0,8-a)),(old,old,old))
            self.assertEqual(examine((a,8-a,0,0)),(old,old,old))

    def test_peak(self):
        lo,hi = peak_interval()
        # This grid point exceeded the original proposed continuum maximum.
        x,y,_ = examine((0,9,45,10))
        self.assertEqual(abs(x-y),F(3645,26752))
        self.assertLess(abs(x-y),lo)
        self.assertLess(lo,hi)
        self.assertLess(hi-lo,F(1,10**18))
