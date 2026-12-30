"""What can be learned from repeated answers about a latched command?"""
from fractions import Fraction as F
import unittest
from . import reports as r


class Replies(unittest.TestCase):
    def test_selectors_and_thresholds(self):
        for n in range(2, 8):
            row = r.rules(n)
            self.assertEqual(row["mismatches"], 0)
            self.assertEqual(row["essential"], [[1]*n, [n]*n])
            self.assertEqual(row["max_changes"], 2*(n//2))

    def test_physical_readouts(self):
        for length in (4, 10):
            x = r.readings(1, length)
            self.assertEqual(x, r.readings(0, length))
            self.assertEqual(x, r.readings(F(1, 2), length))
            self.assertEqual(x["single_gaps"], 0)
            self.assertEqual(x["agreement_errors"], 0)
            self.assertEqual(x["pair"], ["2/3", "0"])
            self.assertEqual(x["triple"], ["1", "0"])

    def test_reset_and_noise(self):
        for stable in (0, F(1, 2), 1):
            for e in (0, F(1, 8), F(1, 2)):
                row = r.controls(stable, e)
                self.assertEqual(F(row["distance"]), F(2, 3)*stable*(1-2*e)**2)
                self.assertEqual(F(row["calibrated"]), F(row["distance"]))

    def test_adaptive_ceiling(self):
        for n in range(2, 5):
            best = r.adaptive(n)
            self.assertEqual(F(best["distance"]), F(2*(n//2), n))
            self.assertEqual(best["trees"], 2**(3*n))
