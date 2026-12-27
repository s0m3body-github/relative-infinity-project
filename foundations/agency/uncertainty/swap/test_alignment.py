from fractions import Fraction as F
from unittest import TestCase
from . import alignment as a


class Wiring(TestCase):
    def test_independent(self):
        for j in (((1,2),(2,4)),((0,0),(1,3))):
            self.assertEqual(a.direct(j,(3,)),F(1,2))
            self.assertEqual(a.direct(j,(1,1,1)),F(1,2))

    def test_exact_copy(self):
        j = ((1,0),(0,1))
        self.assertEqual(a.direct(j,(4,)),F(1,16))
        self.assertEqual(a.direct(j,(2,2)),F(1,8))
        self.assertAlmostEqual(a.integral(j,(4,)),1/16,places=11)
