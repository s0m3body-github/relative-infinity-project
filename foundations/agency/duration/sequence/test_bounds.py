"""Small independent enumerations for the schedule and timing adversaries."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import comb
import unittest

from . import bounds


class Distribution(unittest.TestCase):
    def test_shuffle_oracle(self):
        for k in range(1, 7):
            counts = Counter()
            for order in permutations(range(6)):
                remaining = list(range(6))
                hits = 0
                for target in order:
                    hits += target in remaining[:k]
                    remaining.remove(target)
                counts[hits] += 1
            tails = bounds.tails("order", 1, states=k)
            for x in range(8):
                self.assertEqual(
                    tails[x], Fraction(sum(n for h, n in counts.items() if h >= x), 720)
                )

    def test_binary_and_ternary_first_encounters(self):
        for test, n, choices in [("move", 72, 2), ("scale", 48, 3)]:
            t = bounds.tails(test, 24)
            for h in range(n + 1):
                self.assertEqual(
                    t[h] - t[h + 1],
                    Fraction(comb(n, h) * (choices - 1) ** (n - h), choices**n),
                )

    def test_dependence_penalty(self):
        t = bounds.tails("order", 24)
        w = bounds.tails("order", 24, bonus=10)
        self.assertTrue(all(x <= y for x, y in zip(t, w)))
        self.assertEqual(
            w[144],
            Fraction(13, 30) ** 24
            * Fraction(1, 2) ** 24
            * Fraction(3, 5) ** 24
            * Fraction(23, 30) ** 24,
        )
        self.assertEqual(t[0], 1)
        self.assertEqual(t[-1], 0)


class Timing(unittest.TestCase):
    def test_extreme_timestamps(self):
        for y in permutations([0.389, 0.443, 0.752]):
            x = (0.32, 0.57, 0.71)
            for ms in (0, 5, 10, 20, 100):
                at_extremes = []
                for p in product((-ms / 1000, ms / 1000), repeat=4):
                    altered = tuple(a + r - l for a, l, r in zip(y, p, p[1:]))
                    at_extremes.append(bounds.readout(x, altered, (1.6, 2.4, 3.6), 0))
                robust = bounds.readout(x, y, (1.6, 2.4, 3.6), ms)
                self.assertEqual(robust, tuple(all(h) for h in zip(*at_extremes)))

    def test_ties_and_reversal(self):
        t = (1.6, 2.4, 3.6)
        self.assertEqual(
            bounds.readout((0.3, 0.5, 0.8), (0.5, 0.5, 1), t, 0), (False, False, False)
        )
        self.assertEqual(
            bounds.readout((0.3, 0.5, 0.8), (0.8, 0.5, 0.3), t, 0), (False, False, True)
        )
        self.assertEqual(
            bounds.readout((0.3, 0.5, 0.8), (0.3, 0.5, 0.8), t, 0), (True, True, True)
        )
