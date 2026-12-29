from fractions import Fraction as F
from unittest import TestCase
from .edge import threshold, first, fixed, correlated, biased
from .bit import optimal


class StaticAndMoving(TestCase):
    def test_limit(self):
        v = F(7,10)
        self.assertEqual(threshold(v),F(149,200))
        self.assertIsNone(first(v,threshold(v)))
        self.assertEqual(first(v,F(1))[0],3)
        self.assertEqual(fixed(v,3),v+v*(1-v*v)/4)
        self.assertEqual(biased(v,3)[0],fixed(v,3))

    def test_onset(self):
        for v in (F(1,2),F(7,10)):
            for c in (F(3,4),F(1)):
                n,extra,_ = first(v,c)
                rows = optimal(v,c,n)
                self.assertEqual(rows[-2][0],v)
                self.assertEqual(rows[-1][0],v+extra)
                self.assertEqual(correlated(v,c,F(0),n)[0],v+2*extra)

    def test_frozen_sensor(self):
        for c in (F(0),F(1,2),F(1)):
            self.assertEqual(correlated(F(2,5),c,F(1),5)[0],F(2,5))
