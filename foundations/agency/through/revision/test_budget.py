from fractions import Fraction as F
import unittest
from . import budget as b


class TestBounds(unittest.TestCase):
    def test_direct_blind(self):
        for m in range(7):
            for u in range(m+1):
                self.assertEqual(b.residual(m, u), b.enumerate_risk(m, u))

    def test_symmetric(self):
        for k in range(6):
            for r in range(6):
                a, f = b.bound(5, k, r)
                self.assertEqual((a, f), b.bound(5, 5-k, r))
                self.assertLessEqual(a, f)
                if r == 0:
                    self.assertEqual(a, f)
                if r == 5:
                    self.assertEqual(a, 0)

    def test_oracle(self):
        row = b.trial("4-2")[0]
        self.assertGreater(row["active"], row["blind_ceiling"])
        self.assertLessEqual(row["active"], row["adaptive_ceiling"])

    def test_trial_budget(self):
        self.assertIsNone(b.required(2.5, 0, 0))
        self.assertEqual(b.required(2.7, .1, 0)["n"], 262144)
        self.assertIsNone(b.required(2.7, .15, 0))
        self.assertGreater(b.required(2.7, .01, .01)["n"], b.required(2.7, 0, 0)["n"])

    def test_parity_box(self):
        self.assertEqual(b.vertex(4, 3, 1, -1), F(7, 2))
