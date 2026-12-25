"""Independent controls on tick arithmetic, resolution and the evidence register."""
from fractions import Fraction as Q
import unittest

from . import count


class Returns(unittest.TestCase):
    def test_exact_unloaded_control_and_monotonicity(self):
        old = count.ticks(0, 0, 8)
        self.assertEqual(old, [(2*i-1, 2*i) for i in range(1, 9)])
        for k in (Q(1, 10**6), Q(1, 100)):
            for mass in (1, 3):
                rows = count.ticks(k, k/mass, 8)
                self.assertEqual(rows[1][1]-rows[0][1], 2*(1+2*k/mass)*(1+2*k/mass+2*k))
                self.assertEqual(rows[:2], count.ticks(k, k/mass, 2))
                self.assertTrue(all(b[1] > a[1]+2 for a, b in zip(rows, rows[1:])))

    def test_strict_separation_and_gain(self):
        self.assertFalse(count.separated(2+Q(2, 256*5), Q(1), Q(1)))
        self.assertTrue(count.separated(2+Q(2, 256*5)+Q(1, 10000), Q(1), Q(1)))
        self.assertFalse(count.separated(2+Q(2, 256*5)+Q(1, 10000), Q(9999,10000), Q(10001,10000)))

    def test_repeated_reductions_and_hidden_cost(self):
        self.assertIsNone(count.credit([], []))
        self.assertEqual(count.credit(["one", "one"], ["one"]), 2)
        self.assertEqual(count.credit(["one", "two"], ["one", "two"]), 3)
        self.assertEqual(count.credit(["one", "two"], ["one"]), 2)
