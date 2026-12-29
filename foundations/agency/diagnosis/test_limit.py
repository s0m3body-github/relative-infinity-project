from fractions import Fraction as F
import unittest

from .limit import separating, independent, frontier


class Checks(unittest.TestCase):
    def test_strict_at_a_tie(self):
        r = [F(1, 2), F(1), F(2)]
        self.assertIsNone(separating(r[0], r[1], r, r))
        self.assertIsNotNone(separating(r[0], r[2], r, r))
        self.assertIsNone(independent(r))
        self.assertIsNotNone(independent(r+[F(3)]))

    def test_optional(self):
        v = [(F(1, 2), F(1, 4)), (F(1, 2), F(3, 4))]
        z = frontier(v, F(0))
        self.assertEqual(z[0], F(1, 2))
        self.assertEqual(z[-1], F(5, 8))
