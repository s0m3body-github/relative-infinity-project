from fractions import Fraction as F
import unittest

from ..odds.prior import marks
from .station import channels, kernel, check


class Station(unittest.TestCase):
    def test_baseline(self):
        c = channels(F(1,2))
        self.assertEqual(c["E"], tuple(z/F(7,8) for z in marks(True)[2]))
        self.assertEqual(c["D"], (F(9,32),F(10,32)))
        self.assertEqual(kernel(c["E"],c["D"]), (0,F(1,2)))

    def test_rare(self):
        c = channels(F(1))
        self.assertIsNone(kernel(c["E"],c["D"]))
        self.assertIsNone(kernel(c["D"],c["E"]))
        self.assertEqual(c["D"],(F(1,16),F(1,8)))
        self.assertTrue(check(F(1,2),F(1))["crossed"])

    def test_edge(self):
        for p in (F(0),F(1,4),F(1,2),F(3,4),F(1)):
            for b in (F(0),1/(1+2*p),F(1)):
                self.assertEqual(check(p,b)["count"],64)
