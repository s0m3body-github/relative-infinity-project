"""Regression of the common spatial sensor bound and the original first update."""
import unittest
import numpy as np
from . import onset as o


class Onset(unittest.TestCase):
    def test_eliminate(self):
        for a,b in ((1.,.25),(-.3,1.3),(0.,10.)):
            u,v = .75,.25
            x,y = [a*t+b*t**3 for t in (u,v)]
            self.assertAlmostEqual(o.eliminate(x,y,u,v),a)
            self.assertLessEqual(o.floor(a,u,v),max(abs(x),abs(y))/2+1.e-14)

    def test_kick(self):
        for model in ("old","full"):
            z = o.trial(model+"-64-16-sphere-four-axis")
            self.assertLess(max(z["errors"].values()),1.e-10)
            self.assertGreater(z["rows"][0]["bound"],1.e-10)

    def test_diagonal(self):
        z = o.trial("full-64-32-sphere-eight-body")
        self.assertLess(z["rows"][0]["bound"],1.e-14)
        self.assertLess(max(z["errors"].values()),1.e-10)
