"""An all-launch claim needs control of every endpoint, including the origin."""
from fractions import Fraction as F
from unittest import TestCase
from . import speed as s


class Speed(TestCase):
    def test_candidate(self):
        self.assertIn((0, 0, 3), s.WALLS)
        self.assertTrue({F(i, 4) for i in range(4)} <= s.candidates(0, 1))

    def test_constant(self):
        for d in range(1, 13):
            v = F(1, d)
            signatures = {tuple(x % 2 for x in hits[:3]) for _, _, _, hits in s.m.cells(v)}
            self.assertEqual(s.constant(v), len(signatures) == 1)
