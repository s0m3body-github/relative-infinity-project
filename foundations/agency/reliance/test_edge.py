from fractions import Fraction as F
import unittest

from .channel import counts
from .edge import bounds, experiment, tape
from .plans import Planner


class Option(unittest.TestCase):
    def test_denial(self):
        for d in (0,1):
            self.assertEqual(tape(d),counts(3,d))

    def test_first_cost(self):
        w = F(7,100)
        lo,hi = bounds(w)
        self.assertEqual((lo,hi),(F(10400,11207),F(13,14)))
        p = (lo+hi)/2
        trial = experiment(p,w)
        self.assertLess(trial["live"],F(7,8))
        self.assertGreater(trial["score"],F(49,64))
        self.assertLess(trial["replay"],F(49,64))
        self.assertEqual(Planner(w,False).value(2,6,p),F(49,64))
        self.assertEqual(Planner(w,True).value(2,6,p),trial["score"])

    def test_limits(self):
        for w in (F(0),F(1,14),F(1,2)):
            self.assertEqual(*bounds(w))
        for p in (F(1,2),F(13,14)):
            self.assertEqual(experiment(p,F(7,100))["score"],
                             experiment(1-p,F(7,100),sense=1)["score"])
