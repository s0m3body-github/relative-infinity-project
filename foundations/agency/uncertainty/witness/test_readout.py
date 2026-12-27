from unittest import TestCase
from math import pi,sqrt,sin
from . import readout as r


class Arrival(TestCase):
    def test_chsh(self):
        for t in (0.,.2,pi/2):
            self.assertAlmostEqual(r.last(t)["score"],2*sqrt(2)*sin(t))
        self.assertAlmostEqual(r.last(pi/2)["closed"],0.)

    def test_return(self):
        info = r.trial("X",15)
        self.assertFalse(info["flags"])
        self.assertAlmostEqual(info["joint"],1.)
        self.assertAlmostEqual(info["old_new"],0.)

    def test_one(self):
        self.assertIsNone(r.trial("X",1)["initial"])
