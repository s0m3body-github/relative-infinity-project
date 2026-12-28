from fractions import Fraction as F
import unittest

from . import frontier as f


class FinalChoice(unittest.TestCase):
    def test_support(self):
        for m in (5,6):
            row = f.audit(m,F(8,9))
            self.assertEqual(row["price"],F(65,752))
            self.assertEqual(row["height"],F(2891,3384))
            self.assertEqual(row["mix"],F(7,47))
            self.assertEqual(row["floor"],F(42161,54144))
            self.assertFalse(row["flags"])

    def test_thresholds(self):
        self.assertEqual(f.at(F(8,9),F(65,6664),"both"),
                         (F(907,1088), F(7139,9216)))
        self.assertEqual(f.at(F(8,9),F(65,6664),"hit"),
                         (F(955,1088), F(7139,9216)))
        for m in (5,6):
            self.assertFalse(f.reversal(m)["flags"])

    def test_price(self):
        self.assertLess(f.audit(5,F(8,9))["price"], f.audit(5,F(15,16))["price"])
