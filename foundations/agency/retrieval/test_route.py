from dataclasses import replace
from fractions import Fraction as F
import unittest

from .line import Route, optimize
from .world import check, departures, transit
from ..retention import loan


class RouteControls(unittest.TestCase):
    def test_free_reference(self):
        for z in (F(0),F(1,2),F(1)):
            for t in (0,1,4,8,16):
                way = Route(t,0)
                now = optimize(z,way)
                old = loan.optimize(z,way.p,F(15,16)**t,price="optional")
                for key in ("score","event","paid","births","alive"):
                    self.assertEqual(now[key],old[key])
                self.assertEqual(check(now,z,way),[])

    def test_path(self):
        route = Route(3,3,s=F(3,4))
        for b in (0,1):
            sent = departures(route,b)
            self.assertEqual(sum(sent.values()),1)
        self.assertEqual(transit(route)["returned"],F(3,4)**6)
        self.assertEqual(transit(route)["reached"],F(3,4)**3)
        late = replace(route,budget=5)
        self.assertEqual(transit(late)["returned"],0)
        self.assertEqual(optimize(F(0),late)["paid"],0)
        self.assertEqual(optimize(F(0),late,"force")["score"],0)

    def test_disturbance_and_bill(self):
        for z in (F(0),F(1,8),F(1,2)):
            for mode in ("visit","copy","replay"):
                for turn in (None,F(1),F(0),F(-1)):
                    way = Route(1,1,mode,turn=turn)
                    policy = optimize(z,way)
                    self.assertEqual(check(policy,z,way),[])
                    self.assertEqual(policy["event"],F(9,1024))
                    if mode=="replay" or turn==0:
                        self.assertEqual(policy["paid"],0)
            self.assertEqual(optimize(z,Route(1,1,fee=2))["paid"],0)
