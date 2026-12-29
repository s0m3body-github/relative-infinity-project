from fractions import Fraction as F
import unittest

from .prior import H, gates, histories, rule, check, worst, conservative


class Mortality(unittest.TestCase):
    def test_gateway(self):
        self.assertEqual(gates(), (F(3,64), F(1,64)))
        a, b, _, _ = rule(*histories(0,False))
        self.assertEqual((a,b), (F(1,4), F(1,4)))

    def test_lost(self):
        for loss in (False, True):
            a,b = conservative(loss)
            self.assertLess(a,b)
            self.assertEqual(a+3*b, 1)
            self.assertEqual(worst(a,b,F(0)), (F(3,4), F(3,4)))
            for keep in (F(1,1000), F(1,4), H, F(1)):
                self.assertLess(worst(a,b,keep)[0], F(3,4))

    def test_endpoints(self):
        for n in (0,1,3,7):
            for loss in (False, True):
                self.assertFalse(check(n,loss)["flags"])
