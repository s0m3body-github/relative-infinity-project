from fractions import Fraction as F
import unittest
from math import comb
from . import degree as d


class DegreeTests(unittest.TestCase):
    def test_triples(self):
        for n in (16, 24, 32, 48):
            weights = d.counter(n)
            self.assertEqual(sum(weights.values()), 1)
            for j in (1, 2, 3):
                self.assertEqual(sum(comb(k, j)*v for k, v in weights.items()), comb(n, j)*d.E**j)
            self.assertNotEqual(weights[n], d.E**4)

    def test_supersets(self):
        for n in (4, 7, 9):
            for r in d.RATES.values():
                for j in range(4):
                    self.assertEqual(d.envelope(n, r, j), d.direct(n, r, j))

    def test_no_claim_when_every_slot_available(self):
        for name in d.REGIMES:
            self.assertEqual(d.bound(name, 32, F(1), F(0)), 0)

    def test_robustness(self):
        for name in d.REGIMES:
            self.assertEqual(d.bound(name, 32, F(1, 4), F(0), target=0), 0)
            for tol in (F(0), F(1, 100), F(1, 10)):
                floor = d.bound(name, 32, F(1, 4), tol)
                if tol == 0:
                    self.assertGreater(floor, d.base(25))
                self.assertLessEqual(floor, d.previous_floor())

    def test_tolerance_in_short_runs(self):
        for n in (16, 24, 28, 32, 36):
            for name in ("histogram", "three_plus"):
                for r in d.RATES.values():
                    curve = [d.bound(name, n, r, t) for t in d.TOLS]
                    self.assertEqual(curve, sorted(curve, reverse=True))

    def test_deletion(self):
        for r in d.RATES.values():
            self.assertTrue(d.adaptive(r))
