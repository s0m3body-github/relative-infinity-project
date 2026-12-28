"""Meter boundaries, gauge shifts, and joint selection with ties included."""
from fractions import Fraction as F
from itertools import product
import unittest

from .origin import affine, measure, sign, sweep


class Calibration(unittest.TestCase):
    def test_signed_ties(self):
        for p in product((F(-7, 2), F(-1, 2), F(5, 2)), repeat=3):
            for c in (0, 1, F(1, 4)):
                expected = sum(w*round(x+c) for x, w in zip(p, (1, -2, 1)))
                self.assertEqual(measure(p, c), expected)
                self.assertEqual(measure(p, c+2, -2), expected)

    def test_extreme_votes(self):
        zero = (0, 0, 0)
        self.assertEqual(set(affine(zero)), set(range(-2, 3)))
        self.assertEqual(set(affine((1, 0, 0))), {0, 1, 2})
        for p in (zero, (F(-1, 3), 0, 1), (20, 0, -7)):
            reachable = affine(p)
            for m, (c, slope) in reachable.items():
                self.assertEqual(measure(p, c, slope), m)
                self.assertLessEqual(max(abs(c), abs(slope)), 1)
            for i, j in product(range(-6, 7), repeat=2):
                self.assertIn(measure(p, F(i, 6), F(j, 6)), reachable)

    def test_zero_measure_abstention(self):
        p = (F(1, 2), F(-1, 2), F(1, 2))
        row = sweep([[p]])
        self.assertEqual(row["perfect"], "1")
        self.assertEqual(row["zero"], [0, 1, 0])
        self.assertEqual(row["half"], [1, 0, 0])
        self.assertEqual(row["isolated"], [["0", 0, 1, 0, 1]])
        self.assertEqual(row["min_correct"], 0)

    def test_incompatible_preparations(self):
        a = (F(1, 10), 0, F(1, 10))
        b = (F(-1, 10), F(1, 10), F(-1, 10))
        row = sweep([[a], [b]])
        self.assertEqual(row["perfect"], "0")
        self.assertEqual(row["safe_fraction"], "4/5")
        self.assertEqual(row["safe"]["worst_correct"], 0)
        self.assertEqual(row["safe"]["blanks"], 2)
        self.assertEqual(row["half"], [1, 0, 1])
        self.assertEqual(sign(measure(b)), 0)

    def test_strict_error(self):
        row = sweep([[(0, 4, 0)]])
        self.assertIsNone(row["safe"])
        self.assertEqual(row["safe_fraction"], "0")
        self.assertEqual(row["perfect"], "0")
