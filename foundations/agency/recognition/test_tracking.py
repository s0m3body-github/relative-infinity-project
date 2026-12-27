"""An undetected swap is a different cost from one isolated ambiguity."""
from fractions import Fraction as F
import unittest
from . import tracking as t


class Tracking(unittest.TestCase):
    def test_time_and_leakage(self):
        for b in (1, 4):
            k = 1 << b
            for kind, answer in (("blind", F(1,k)), ("whole", F(k+1, 2*k)),
                                 ("bits", F(3,4)**b), ("copy", F(1)), ("lag", F(1,k))):
                row = t.experiment(b, kind)
                self.assertFalse(row["flags"])
                self.assertEqual(F(row["collision"]), answer)
                if kind == "blind":
                    self.assertEqual(F(row["cost"]), 2*(1-answer))

    def test_retain(self):
        row = t.follow([F(1,2)]*12, 0, 0)
        self.assertEqual(row["error"][0], "1/4")
        self.assertEqual(row["error"][-1], "1/8192")
        self.assertEqual(t.follow([F(1)]*12, 1, 1)["score"], "1/2")

    def test_source(self):
        self.assertTrue(t.check_source())
        row = t.experiment(4, "zero")
        self.assertEqual(row["scores"]["A"], "1/2")
        self.assertEqual(row["scores"]["locked"], "1/2")
        self.assertLess(F(row["scores"]["B-predicted"]), F(row["scores"]["B"]))
