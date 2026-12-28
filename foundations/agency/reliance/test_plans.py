"""Check continuous-prior optimization against a different, forward calculation."""
from fractions import Fraction as F
from itertools import product
import unittest

from .plans import add, hull, Planner
from .audit import tree


class Plans(unittest.TestCase):
    def test_merge(self):
        for a,b in product((((2,12),(6,9),(7,6),(8,1)),((2,0),),((0,8),(3,7),(4,6))),repeat=2):
            expected = hull((x+u,y+v) for (x,y),(u,v) in product(a,b))
            self.assertEqual(add(a,b),expected)
        self.assertEqual(hull([(1,4),(2,2),(4,1),(3,2),(1,3)]),((1,4),(4,1)))

    def test_direct(self):
        for w,keep in product((F(0),F(1,32),F(1,2)),(True,False)):
            plans = Planner(w,keep)
            for h,b,p in product((1,2,3),(2,4,9),(F(1,2),F(7,8),F(1))):
                self.assertEqual(plans.value(h,b,p),tree(h,b,p,w,keep))

    def test_payoff(self):
        for keep in (True,False):
            plan = Planner(F(0),keep)
            self.assertEqual(plan.value(1,3,F(1)),F(119,128))
            self.assertEqual(plan.value(1,2,F(1)),F(231,256))
            self.assertEqual(plan.value(2,6,F(1,2)),F(49,64))
            self.assertEqual(plan.value(2,0,F(1)),F(49,64))
