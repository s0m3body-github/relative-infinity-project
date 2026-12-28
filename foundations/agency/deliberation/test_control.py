"""Intervention scope, returned bit and one-address budget."""
from fractions import Fraction as F
import unittest
from . import control


class Access(unittest.TestCase):
    def test_return(self):
        for report in range(2):
            for actual in range(2):
                new = control.first(report, actual, 3, 1)
                self.assertEqual(control.address(report, new, False), actual)

    def test_exact(self):
        r = control.check(3, F(0), F(0))
        self.assertEqual(r["flags"], [])
        self.assertEqual((r["remember"], r["erase"], r["always_erase"]),
                         (15/16, 23/32, .5))
        self.assertEqual((r["effect"], r["both"]), (105/128, 7/8))

    def test_breaks(self):
        for e, s in ((F(1,2), 0), (0, F(1,2)), (F(1,8), F(3,4)), (1, 0), (1, 1)):
            self.assertFalse(control.check(1, e, s)["flags"])
