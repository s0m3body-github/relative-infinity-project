from unittest import TestCase
from . import policy


class Experience(TestCase):
    def test_learning(self):
        row = policy.law(16)
        self.assertGreater(row["trained"],row["fixed"])
        self.assertLessEqual(row["redraw"],row["fixed"])
        self.assertLess(row["reversed"],row["fixed"])
        self.assertLessEqual(row["trained"],row["informed"])
        self.assertAlmostEqual(policy.law(0)["trained"],row["fixed"])
