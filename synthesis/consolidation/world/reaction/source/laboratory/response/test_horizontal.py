"""Calibrated pixels, reversal sign, phase winding and two different scales."""
import unittest
import numpy as np
from . import horizontal as h


class Horizontal(unittest.TestCase):
    def test_graph(self):
        for p in h.panels():
            self.assertLess(p["deviation"],.003)
            self.assertLess(max(abs(p["y"]-p["curve"])),.09)
            self.assertEqual(len(p["y"]),70)
            self.assertGreater(max(p["y"]),.59)
            self.assertLess(min(p["y"]),-.44)

    def test_model_and_reversal(self):
        q = np.array([.62,.135,.7,.14,.3,-1.])
        for sign in (-1,1):
            t = np.linspace(-np.pi,np.pi,128,endpoint=False)
            signal = h.asymmetry(q,h.X,sign,t[:,None])
            z = h.read(q,sign,h.mask("left"),"matched",signal)
            self.assertLess(max(abs(h.wrap(z-t))),1.e-12)
        a = h.asymmetry(q,h.X,1,q[2])
        f = h.fit(np.array([a,a]),"full",h.mask("all"))
        np.testing.assert_allclose(f["q"][0],q,atol=2.e-6,rtol=0.)

    def test_two_clouds(self):
        for i in (4,5):
            for j in range(3):
                delta = h.clouds(i,j)
                self.assertAlmostEqual((delta[0]-delta[1])*h.SCALE[j],h.ROWS[4*i+j]["local"],places=7)

    def test_interval_sign(self):
        m = np.array([1.,-2.,0.])
        z = h.intersect(m,np.array([1.,-3.,-.3]),np.array([3.,-1.,.3]),np.arange(3))
        self.assertEqual(z["range"],[1.,1.5])
        self.assertFalse(h.intersect(m,np.array([1.,-3.,.1]),np.array([3.,-1.,.3]),
                                     np.arange(3))["ok"])

    def test_uniform_shift(self):
        u = np.arange(4096)*(2*np.pi/4096)
        for t in (0.,.058,.212):
            a = .12*(np.cos(u+t)-np.cos(u))
            self.assertLess(abs(a.mean()),1.e-15)
            self.assertLessEqual(abs((a*(1+.5*np.cos(u))).mean()),
                                 np.ptp(a)*.5*np.mean(abs(.5*np.cos(u)))+1.e-15)
