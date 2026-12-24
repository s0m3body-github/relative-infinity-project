"""Bounds for adjacent apertures in a piecewise linear light distribution."""
from math import pi
import unittest
import numpy as np
from . import aperture as a


class Acceptance(unittest.TestCase):
    def test_constant(self):
        edges = np.linspace(.75,1.75,65)
        x = np.unique(np.r_[-edges,0.,edges])
        s = np.ones_like(x)
        l,r = a.sides(x,s,edges,4.)
        np.testing.assert_allclose(l+r,.5*np.sin(4*edges),atol=2.e-14)
        q,t = a.sides(x,s,edges,0.)
        np.testing.assert_allclose(q+t,2*edges,atol=2.e-14)

    def test_measured_visibility(self):
        x,s,d = a.curve("blue","blue",64)
        self.assertTrue(min(s)>=0.)
        for k in ("1.4","1.5","1.6"):
            p = a.coefficients(x,s,d,np.array([2*pi/float(k)]),.002)
            observed = a.OLD["results"]["blue_blue_positive"]["red/1.75"][k]
            self.assertAlmostEqual(p["v"][0],observed["local"],places=9)
            self.assertGreater(p["upper"][0],p["v"][0])

    def test_inverse(self):
        x = np.linspace(-1.75,1.75,257)
        c = 2*pi/1.5
        s = 1+.08*x
        d = s*(.3*np.cos(c*x)+.4*np.sin(c*x))
        curves = a.coefficients(x,s,d,np.array([c-.004,c,c+.004]),.004)
        self.assertAlmostEqual(curves["v"][1],.5,delta=.0003)
        self.assertGreater(min(curves["upper"]),.5)

    def test_asymmetry(self):
        q = a.run("blue_blue_64")
        for r in ("0.75","1.0"):
            self.assertGreaterEqual(q["free/"+r]["sample"],q["centred/"+r]["sample"])
            self.assertGreaterEqual(q["free/"+r]["upper"],q["free/"+r]["sample"])
        self.assertGreater(q["centred/0.75"]["sample"],q["centred/1.0"]["sample"])
