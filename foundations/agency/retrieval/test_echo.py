from dataclasses import replace
from fractions import Fraction as F
import unittest

from .line import Route, optimize
from .echo_study import frozen_value, ceiling, observed
from .world import execute


class HiddenLaunch(unittest.TestCase):
    def test_blind(self):
        for turn in (F(-1),F(0),F(7,8),F(1)):
            for kind in ("visit","copy","replay"):
                path = Route(1,1,kind,turn=turn)
                for b in (0,1):
                    self.assertEqual(observed(path,b),(F(9,32),F(7,32))*2)

    def test_switch(self):
        path = Route(1,1,turn=F(1))
        p = optimize(F(0),path,"force")
        for value in (F(-1),F(0),F(1)):
            actual = replace(path,turn=value)
            best = optimize(F(0),actual,"force")
            self.assertEqual(best["alive"],ceiling(actual))
            self.assertEqual(execute(p,F(0),actual)["alive"],frozen_value(actual))
        self.assertEqual(optimize(F(1,2),Route(2,2,turn=F(1)))["paid"],0)

    def test_equality(self):
        for h in (F(6,7),F(-6,7),F(0)):
            self.assertEqual(ceiling(Route(0,0,turn=h)),F(7,8))
            self.assertEqual(optimize(F(1,8),Route(0,0,turn=h))["paid"],0)
