"""Check the frozen camera, aliasing control and conservative variance tail."""
import unittest
from scipy.stats import f
import numpy as np
from . import refine as r


class Refine(unittest.TestCase):
    def test_inactive_fringe(self):
        self.assertAlmostEqual(r.union(np.zeros(4)),12*f.sf(r.w.FAR["ratio"],19,19),places=11)
        self.assertGreater(r.union(np.zeros(4)),r.w.FAR["tail"])
        self.assertGreater(r.union(np.ones(4)),r.union(np.zeros(4)))

    def test_alias(self):
        omega = r.w.b.phase(60,100.)
        self.assertLess(abs(omega*.125-2*np.pi),.4)
        self.assertLess(abs(omega*2/64),np.pi/2)

    def test_original_grid(self):
        a = r.source(2.,32,192)
        b = r.w.p.source(2.,"hi")
        for x,y in zip(a,b):
            np.testing.assert_allclose(x,y,atol=1.e-14)
        point = r.w.OLD["examples"]["60/both"]
        z = r.w.components(a,60,4,32)
        old = r.OLD["settings"]["1000/2.0/4/75/both"]["60"]
        np.testing.assert_allclose(r.ports(old,z["amplitude"])*np.exp(-59./75),point["port_totals"])
        self.assertAlmostEqual(r.w.score(60,z,r.ports(old,z["amplitude"]))["off"],old["off"])

    def test_zero_velocity(self):
        v,s,h,q = r.source(.5,64,192)
        self.assertAlmostEqual(s.sum(),1.)
        self.assertAlmostEqual(h[v==0][0],.5,places=6)
        self.assertAlmostEqual(q[v==0][0],1.,places=9)
