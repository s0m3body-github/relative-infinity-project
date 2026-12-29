from fractions import Fraction as F
import unittest

from .channel import PAIR, OLD, R, law, contrast, likelihood, printed, decision, tv
from ..drift.latch import live


class Calibration(unittest.TestCase):
    def test_decision(self):
        self.assertEqual(live((2,6),"-")/2,F(11,64))
        self.assertEqual(live((2,6),"O"),F(1,4))
        for i,v in enumerate(PAIR):
            self.assertEqual(decision(v)["delta"],F(2*i-1,320))
            self.assertEqual(contrast(v),F(2,5))
        self.assertEqual(decision(OLD[1])["buy"],F(605,3328))
        self.assertLess(decision(OLD[0])["delta"],0)
        self.assertEqual(R,F(7,8))

    def test_moments(self):
        for v in (*PAIR,*OLD,law(0,1),law(1,1)):
            for times,marks in (((0,2,4,5),(1,1,1,-1)),((0,0,1,1),(-1,1,-1,1))):
                self.assertEqual(likelihood(v,times,marks)[0],printed(v,times,marks))
        self.assertEqual(tv(1),0)
        self.assertEqual(tv(2),F(1,25))
        self.assertEqual(tv(3),F(1,25))
        self.assertLess(tv(4),tv(3))
