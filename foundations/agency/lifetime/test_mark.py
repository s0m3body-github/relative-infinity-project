import unittest
from fractions import Fraction as F

from . import mark


class Transfer(unittest.TestCase):
    def test_account(self):
        for rate in (F(0), F(1,10), F(7,72), F(1,2), F(1)):
            table = mark.frozen(rate, F(0))
            self.assertEqual(table["charged"], F(27,128))
            self.assertEqual(table["marked"], (5909-216*rate)/8192)
            self.assertEqual(table["protected"], F(5909,8192))
            self.assertEqual(table["bit"], table["protected"])

    def test_access(self):
        for s in (F(0), F(1,98), F(1,2), F(1)):
            row = mark.optimize(F(0),s)
            self.assertEqual(row["full"], row["bit"])
            self.assertEqual(row["reserves"],F(23,32))
            self.assertEqual(row["debit"],row["full"])
            self.assertEqual(mark.optimize(F(1),s)["debit"], row["reserves"])

    def test_marks_are_physical(self):
        self.assertEqual(len(mark.RULES),327)
        for rule in mark.RULES:
            self.assertFalse(any(e==5 and m<=2 for e,m,_,_ in mark.history(rule)))
