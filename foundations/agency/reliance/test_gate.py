from fractions import Fraction as F
import unittest

from .gate import Window, shortlist, permitted
from .machine import play
from .plans import Planner


class Contact(unittest.TestCase):
    def test_roundtrip(self):
        self.assertTrue(permitted("2.8e-7"))
        self.assertFalse(permitted("-0.00013"))
        self.assertFalse(permitted("0.0"))

    def test_extremes(self):
        for w in (0,F(6335,262144)):
            for keep in (False,True):
                whole = Planner(w,keep).value(18,54)
                self.assertEqual(Window(range(1,19) if keep else ()).run(w,18),whole)
            table = shortlist(18)
            self.assertTrue(all(m==j for t,row in enumerate(table,1) if t!=15
                                for _,_,m,j in row))
            self.assertLessEqual(play(table,w)["live"],Window([15]).run(w,18))
