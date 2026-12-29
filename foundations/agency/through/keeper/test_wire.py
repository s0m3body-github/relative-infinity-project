from unittest import TestCase
from .wire import launch, arrivals, trial, spin
from .bit import optimal
from fractions import Fraction as F


class DelayedControl(TestCase):
    def test_arrival(self):
        self.assertEqual(arrivals(4,8,7),3)
        self.assertEqual(arrivals(4,8,8),4)
        self.assertEqual(arrivals(1,8,7),0)
        self.assertEqual(arrivals(4,8,None),0)

    def test_feedback(self):
        for mode in ("live","sealed"):
            row = trial(3,F(7,10),F(1),0,8,8,mode)
            self.assertAlmostEqual(row["correlation"],.78925)
            self.assertAlmostEqual(row["decoded"],.78925*2.8)
            self.assertAlmostEqual(row["raw"],0.)
            self.assertAlmostEqual(row["task"],1.)

    def test_interceptions(self):
        for mode,score in (("together",2.8),("substitute",0.),("one",0.),("both",2.8)):
            row = trial(1,F(7,10),F(1),0,8,8,mode)
            self.assertAlmostEqual(row["correlation"],0.)
            self.assertAlmostEqual(row["decoded"],score)
        for z in ("live","sealed","together"):
            self.assertAlmostEqual(trial(4,F(7,10),F(1),0,8,None,z)["correlation"],0.)

    def test_single_transition(self):
        v,c = F(7,10),F(3,4)
        target = float(optimal(v,c,6)[-1][0]*c**3)
        self.assertAlmostEqual(trial(6,v,c,3,6,6,"live")["correlation"],target)
        self.assertAlmostEqual(trial(7,v,c,2,6,5,"live")["correlation"],target)
