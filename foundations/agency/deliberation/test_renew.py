"""Source replacement, access restrictions and a continuous certificate."""
import unittest
from fractions import Fraction as F
from . import renew


class Renewal(unittest.TestCase):
    def test_programs(self):
        for k in (0, 7, 19, 255):
            self.assertEqual(renew.private([k])["flags"], [])
        self.assertEqual(renew.private([15])["peak"], 1024)

    def test_planes(self):
        self.assertEqual(renew.proof()["flags"], [])
        self.assertEqual(renew.bernstein((1, -3, 3, -1), F(0), F(1)), [1, 0, 0, 0])

    def test_tape(self):
        for h in (1, 4):
            self.assertEqual(renew.masks(h)["flags"], [])
        self.assertEqual(renew.strategies()["perfect"], 8)
        self.assertEqual(renew.strategies()["flags"], [])

    def test_local(self):
        self.assertEqual(renew.mixture(0)["flags"], [])
        self.assertEqual(renew.mixture(16)["flags"], [])
