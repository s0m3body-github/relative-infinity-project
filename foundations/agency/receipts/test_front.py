from fractions import Fraction as F
import unittest

from .front import frontier, floor_value, survival, interval
from .contacts import H


class Protection(unittest.TestCase):
    def test_interpolation(self):
        points = frontier([(F(0), F(1)), (F(0), F(0)), (F(1), F(0)), (H, H)])
        self.assertEqual(floor_value(points, H), H)
        self.assertEqual(len(points), 2)

    def test_hindsight(self):
        z = survival((2,4), 1, H, False, False, F(3,4))
        self.assertEqual(z["learn"][0], (F(24579,262144), F(65599,262144)))
        self.assertEqual(z["skip"][0], (F(3,16), F(1,4)))
        self.assertGreaterEqual(z["high"], 0)
        self.assertTrue(any("loss" in signs for signs in interval()["segments"].values()))
