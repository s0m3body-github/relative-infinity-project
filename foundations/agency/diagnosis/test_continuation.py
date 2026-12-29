from fractions import Fraction as F
import unittest

from .continuation import partition, study


class SecondReport(unittest.TestCase):
    def test_strict_witnesses(self):
        # With one empty continuation the middle neutral row can join either side.
        ratios = [F(1, 2), F(1), F(2)]
        self.assertEqual(len(partition(ratios, [F(1)])[0]), 2)
        self.assertEqual(len(partition(ratios, ratios)[0]), 2)
        more = [F(3, 4), F(1), F(3, 2)]
        self.assertEqual(len(partition(ratios, more)[0]), 3)

    def test_new_cost(self):
        row = study((F(3, 4), F(7, 8), F(4, 5), F(499, 500)))
        self.assertEqual(row["counts"][0], 2)
        self.assertGreater(row["counts"][1], 2)
        self.assertGreater(row["optional"]["loss"], 0)
        self.assertGreaterEqual(row["optional"]["binary"], row["optional"]["parity"])
