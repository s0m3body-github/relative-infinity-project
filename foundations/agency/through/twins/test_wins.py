from fractions import Fraction as F
from unittest import TestCase
from .wins import critical,at_least,region


class Ceilings(TestCase):
    def test_exact(self):
        self.assertTrue(at_least(2,2,1,2,4))
        self.assertFalse(at_least(2,2,1,2,3))
        self.assertEqual(critical(1,1,20),F(1,20)-F(1,10**9))

    def test_benchmarks(self):
        self.assertEqual(region(2)["low"],0)
        self.assertEqual(region(2)["core"],0)
        self.assertAlmostEqual(region(8**.5)["low"],.5)
        self.assertAlmostEqual(region(2.5)["core"],.25)
        self.assertAlmostEqual(region(2.5)["break_even"],.125)
        self.assertIsNone(region(3)["low"])
