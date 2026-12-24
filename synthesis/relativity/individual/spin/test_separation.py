"""Exact and adversarial checks on the spin-work precision bound."""

from fractions import Fraction as F
import unittest
from . import separation as s


class Bounds(unittest.TestCase):
    def test_integer_bracket(self):
        for x in (F(1, 111), F(27, 8), F(99), F(1, 8), F(1, 2**95)):
            root = s.cbrt(s.I(x))
            self.assertLessEqual(root.low**3, x)
            self.assertGreaterEqual(root.high**3, x)

    def test_origin_and_reversed_angle(self):
        self.assertTrue(s.loss(s.I(-1, 1)).contains(0))
        self.assertTrue(s.loss(s.I(-1)).overlaps(1 - s.r.cos_bound(s.I(1))))
        self.assertTrue(s.loss(s.I(2)).overlaps(1 - s.r.cos_bound(s.I(2))))
        with self.assertRaises(ValueError):
            s.loss(s.I(-3, 0))

    def test_touch_at_extreme_spins(self):
        for p, f in ((F(7, 8), F(1, 8)), (F(15, 16), F(1, 8)), (F(3, 4), F(1, 8))):
            R = (1 - p) * (1 - f) / (p * f)
            self.assertEqual(p * (1 + R * f / (1 - f)), 1)
            for i in range(11):
                for j in range(11):
                    a, b = F(i, 10), F(j, 10)
                    self.assertLessEqual(
                        p * (1 - f * a) / (1 - f * b),
                        p * (1 + abs(a - b) * f / (1 - f)),
                    )

    def test_earlier_witnesses(self):
        for state in s.BOUND["winner"]["states"]:
            s.point_check(state[:4])
