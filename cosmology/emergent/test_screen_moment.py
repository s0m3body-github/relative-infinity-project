"""Limits of the second-order conversion coefficient."""
import unittest
import numpy as np
from . import screen_moment as q


class Moment(unittest.TestCase):
    def test_vanishing_load(self):
        for a in (.4,.6,.85):
            r = q.predict([a],0.,768)
            data = q.mom.stationary(a)
            want = data["integrated_K"]-data["integrated"]/data["total"]/r["F"]
            self.assertAlmostEqual(r["term"][0],q.MU**2*want,delta=1.e-12)

    def test_single_pair(self):
        a,b = .6,.85
        r = q.predict([a,b],.15,768)
        w = r["w"]
        factor = q.MU**2*np.exp(2*w)*(1+2*w)/(1+w)
        self.assertAlmostEqual(r["term"][1]-r["term"][0],factor*q.mom.FORECAST,delta=1.e-12)

    def test_short_ring(self):
        d = q.predict([.4],.15,384)
        self.assertLess(d["F"],1.)
        self.assertGreater(d["w"],0.)
        self.assertAlmostEqual(q.collective.convert(d["R"],384),1/(1+d["w"]),delta=1.e-13)
