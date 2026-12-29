from fractions import Fraction as F
import unittest

from .backup import split,check
from .channel import PAIR


class Backup(unittest.TestCase):
    def test_reference(self):
        for v in (PAIR,PAIR[:1],PAIR[1:]):
            s = split((2,6),v)
            self.assertEqual(len(s["masks"]),4)
            self.assertLessEqual(s["unread"],s["intact"])
        x = check((3,8),PAIR)
        self.assertEqual(x["intact"]-x["wait"],F(40131,3355443200))
        self.assertEqual(x["unread"],x["wait"])
        self.assertEqual(x["donor"],x["wait"])
