from fractions import Fraction as F
import unittest
from . import learn as m


class TestLearner(unittest.TestCase):
    def test_equal_budgets(self):
        for k in (0, 3, 8):
            for b in (0, 8):
                r = m.predict(8, k, b)
                self.assertEqual(r["active"], r["borrow"])
                self.assertEqual(r["active"], r["oracle"])
        self.assertEqual(m.predict(8, 3, 0)["active"], m.predict(8, 3, 0)["keep"])

    def test_enumerate_small(self):
        for k in range(5):
            for b in range(5):
                self.assertEqual(m.predict(4, k, b)["active"], m.enumerate_small(4, k, b))

    def test_controlled_inversion(self):
        for label in ("all", "burst"):
            for mode in ("active", "borrow", "keep", "expire", "oracle"):
                m.micro(mode, label)

    def test_training(self):
        self.assertEqual(m.error(1, F(1, 8)), F(1, 8))
        self.assertEqual(m.error(3, F(1, 4)), F(5, 32))
        self.assertEqual(m.predict(8, 4, 4, noise=F(0))["active"], F(0))

    def test_design(self):
        row = m.run_case(4, 8)
        self.assertGreater(row["all"]["active"], 2.5)
        self.assertLess(row["all"]["borrow"], 2.5)
        self.assertLess(row["burst"], 2.5)
