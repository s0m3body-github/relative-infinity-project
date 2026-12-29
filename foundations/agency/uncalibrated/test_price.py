from fractions import Fraction as F
import unittest

from .body import STARTS, table, pilot_value
from .price import prefix, terminal, ratio, receipt


class Gift(unittest.TestCase):
    def test_ceiling(self):
        for z in STARTS:
            a,b,c = terminal(z)
            self.assertEqual((a,b),table(z))
            self.assertLessEqual(a,b)
            self.assertLessEqual(b,c)
            self.assertLessEqual(c,ratio(2)*a)

    def test_prefix(self):
        for z in ((1,8),(2,6),(8,8)):
            self.assertEqual(prefix(z,3,0)[0],pilot_value(z,"---",1)["intact"])
            self.assertEqual(prefix(z,3,1)[1],pilot_value(z,"I--",1)["known"])

    def test_support(self):
        for z in ((1,1),(3,3),(8,8)):
            self.assertGreaterEqual(receipt(z,1)[0],0)
