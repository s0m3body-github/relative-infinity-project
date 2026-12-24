"""Retain the additive control and test the interaction derivative and pressure."""
import unittest
import numpy as np
from . import log_dressing as d


class Exponential(unittest.TestCase):
    def test_controls(self):
        for a in d.ANG[:3]:
            z = d.integrals(a)
            self.assertLess(abs(z["single"]-z["exact1"]),1.e-9)
            self.assertLess(abs(z["double"]-z["exact2"]),1.e-8)
        grid = d.p.Grid(384,144)
        old = grid.solve((.6,),.0037418)
        self.assertAlmostEqual(old.energy,2.258422,delta=1.e-6)
        self.assertGreater(old.scalar,old.energy)

    def test_free(self):
        for b in (0.,.1):
            v = d.solve((.6,.85),1,0.,b,144)
            self.assertAlmostEqual(v["energy"],4*np.exp(b)*(np.sin(.6)+np.sin(.85)),places=9)
            self.assertLess(max(abs(x) for x in v["local"]),1.e-10)

    def test_derivative_and_inertia(self):
        arg = ((.6,),1,d.ALPHA)
        z = d.solve(*arg,0.,160)
        h = .0001
        db = (d.solve(*arg,h,160)["energy"]-d.solve(*arg,-h,160)["energy"])/(2*h)
        self.assertAlmostEqual(db,z["source"],delta=2.e-8)
        self.assertLess(abs(z["virial"]),1.e-9)
        self.assertLess(abs(z["mechanical"]),1.e-9)
        self.assertLess(z["source"],z["energy"])
        self.assertGreater(z["inertia"],z["energy"])

    def test_weak_local_shift(self):
        for a in d.ANG[:3]:
            r = d.weak(a,64,0.,192)
            self.assertAlmostEqual(r["local"],d.H(a),delta=.005)
