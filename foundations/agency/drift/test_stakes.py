from fractions import Fraction as F
import unittest

from .stakes import value, upper, solve


class Stakes(unittest.TestCase):
    def test_intersection(self):
        ans = upper({F(1,2):(3,0)},{F(1,2):(0,4)})
        self.assertEqual(ans,{F(1,2):(3,0),F(3,4):(0,4)})
        self.assertEqual(value(ans,F(7,8)),F(7,2))

    def test_witness(self):
        z = solve((7,6,8,8),1)
        self.assertLess(z["target"]["ordinary_I_minus_O"],0)
        self.assertGreater(z["target"]["safe_I_minus_O"],0)
        self.assertEqual(z["target"]["loss"],F(7413,2097152))
        self.assertTrue(z["opposite"])
        self.assertGreater(z["radius"],0)

    def test_same(self):
        for h in (0,1):
            z = solve((8,8,6,7),h)
            self.assertEqual(z["peak"][0],0)
