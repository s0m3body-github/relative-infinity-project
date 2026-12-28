from dataclasses import replace
from fractions import Fraction as F
import unittest

from .line import Route
from .fold import emitted, evidence, solve, replay, value


class Fold(unittest.TestCase):
    def test_equal_guess(self):
        way = Route(1,1,retention=F(63,64))
        for v in (F(-1),F(0),F(1)):
            a = emitted(way,v,"before",0,0)
            b = emitted(way,v,"after",1,1)
            self.assertEqual(evidence(a,True),evidence(b,True))
            self.assertEqual(a,emitted(way,v,"before",1,1))
            self.assertEqual(b,emitted(way,v,"after",0,0))
            self.assertEqual(sum(a.values()),1)
        self.assertGreater(value(way,F(1),"before"),value(way,F(1),"after"))

    def test_equalities(self):
        path = Route(1,1,retention=F(1))
        for kind,bound in (("before",F(6,7)),("after",F(48,49))):
            self.assertEqual(value(path,bound,kind),F(7,8))
            self.assertGreater(value(path,bound+F(1,65536),kind),F(7,8))
            self.assertEqual(solve(F(0),path,bound,kind)["paid"],0)

    def test_deadline(self):
        for kind in ("before","after","early"):
            path = Route(1,1,retention=F(1))
            for way in (path,replace(path,fee=2),replace(path,s=F(255,256))):
                w = solve(F(1,8),way,F(1),kind)
                for sign in (0,1):
                    self.assertEqual(w["score"],replay(w,F(1,8),way,F(1),kind,sign,6)["score"])
                if way.fee==2:
                    self.assertEqual(w["paid"],0)
