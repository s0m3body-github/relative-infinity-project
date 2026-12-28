from fractions import Fraction as F
import unittest

from .calendar import cover, readout
from .gate import Window


class Calendar(unittest.TestCase):
    def test_antichain(self):
        for order in ((1,2,3),(3,2,1)):
            minimal,maximal,number = cover(order,lambda s:1 in s or {2,3}<=s)
            self.assertEqual(minimal,[[1],[2,3]])
            self.assertEqual(maximal,[[2],[3]])
            self.assertEqual(number,5)

    def test_extremes(self):
        self.assertEqual(cover((2,1),lambda s:False),([],[[1,2]],0))
        self.assertEqual(cover((2,1),lambda s:True),([[]],[],4))

    def test_independent(self):
        for w in (F(0),F(1,128),F(6335,262144)):
            for mask in ((),(1,),(1,3,7),range(1,19)):
                self.assertEqual(readout(18,w,mask),Window(mask).run(w,18))
