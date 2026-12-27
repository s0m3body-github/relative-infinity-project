"""A predictable setting can erase the isolated score advantage."""
from fractions import Fraction as F
import unittest
from . import setting as s


class Questions(unittest.TestCase):
    def test_report(self):
        for p in (F(0), F(1, 4), F(1, 2), F(2, 3), F(1)):
            for name, joint in s.channels(p).items():
                row = s.classical(joint)
                self.assertEqual(row["local"], (1+row["guess"])/2)
                self.assertEqual(row["message"], 1)
                self.assertEqual(row["replay"], 1-p/2)
                if name == "copy-3/5":
                    self.assertEqual(row["guess"], max(p, 1-p, F(3, 5)))

    def test_correlation(self):
        for v in (F(0), F(1, 2), F(1)):
            for reverse in (False, True):
                result = s.trial(F(1, 2), v, reverse)
                self.assertFalse(result["flags"])
                self.assertAlmostEqual(result["aligned"], .5+float(1+v*v)**.5/4)
                self.assertEqual(result["beats"]["late"], bool(v))
                self.assertFalse(result["beats"]["copy-3/4"])

    def test_degenerate_settings(self):
        for p in (F(0), F(1)):
            for reverse in (False, True):
                self.assertFalse(any(s.trial(p, F(1), reverse)["beats"].values()))
