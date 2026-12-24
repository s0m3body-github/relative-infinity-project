"""Momentum exchanged with the sourced field and the passive incident wave."""
from math import cos
import unittest
import numpy as np
from . import exchange as x,universal as u


class Exchange(unittest.TestCase):
    def test_incident_field(self):
        s = u.prepare(.60,.0003,0.,24,"passive")
        s.z.fill(0.)
        x.c.advance(s,24*12)
        i = len(s.x)//2
        self.assertAlmostEqual(s.phi[i+24],.0003*cos(x.c.OMEGA*12),delta=1.e-10)

    def test_sign_and_closure(self):
        for eta in (0.,1.):
            a = x.trace(.6,.0003,eta,.5,24)
            b = x.trace(.6,-.0003,eta,.5,24)
            self.assertLess(a["matter"],0.)
            self.assertAlmostEqual(a["matter"],-b["matter"],delta=1.e-9)
            self.assertAlmostEqual(a["incident"],a["matter"]+a["scalar"],delta=1.e-6)
            self.assertAlmostEqual(a["scalar"],-a["self"],delta=1.e-6)
            self.assertLess(abs(a["total_momentum"]),1.e-6)
