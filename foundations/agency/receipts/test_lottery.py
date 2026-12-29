from fractions import Fraction as F
import unittest

from .lottery import simple, control, common
from .contacts import H


class Lottery(unittest.TestCase):
    def test_exact_gain(self):
        w = F(217,288)
        z = simple(w,F(1,3))
        self.assertGreater(z["life"], 0)
        self.assertGreater(z["contrast"], 0)
        self.assertLessEqual(z["broken"], 0)
        self.assertLess(simple(w,H)["life"], 0)

    def test_open_limit(self):
        z = control(F(1,3))
        self.assertLess(F(217,288), z["end"])
        self.assertEqual(simple(z["end"],F(1,3))["contrast"], 0)

    def test_finite_price(self):
        self.assertIsNotNone(common("361201", F(27,37), F(3,4)))
