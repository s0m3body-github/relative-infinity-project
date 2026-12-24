"""An external clock must read the received wave without using launch speed."""
import unittest
import numpy as np
from . import emission as e


class Receivers(unittest.TestCase):
    def test_blind(self):
        t = np.arange(60)*.5
        a,b = e.blind(t,np.exp(-1.35j*t+.2j),.2*np.exp(-.45j*t-.8j)),e.blind(t,t*0,t*0)
        self.assertAlmostEqual(a["velocity"],.5)
        self.assertAlmostEqual(a["rate"],.675)
        self.assertIsNone(b)

    def test_reciprocity(self):
        x = e.run("0","0.60","0.4","0.001","16")
        y = e.run("0","0.60","-0.4","0.001","16")
        for r in (x,y):
            self.assertLess(r["norm_error"],1.e-9)
            self.assertLess(abs(r["energy_change"]),.0002)
            self.assertLess(abs(r["momentum_change"]),.0002)
            self.assertGreater(r["emitted"],.00001)
            self.assertLess(abs(r["far"]["rate"]-r["centre"]["rate"]),.004)
        self.assertAlmostEqual(x["far"]["velocity"],-y["far"]["velocity"],places=7)

    def test_weak(self):
        x = e.run("third","0.85","0.4","0","16")
        self.assertEqual(x["emitted"],0.)
        self.assertLess(abs(x["far"]["product"]-np.cos(.85*(1+2*.4**2/3))),.004)
        self.assertLess(abs(x["far"]["rate"]-x["near"]["rate"]),.0002)
        self.assertLess(x["far"]["product"],.97*np.cos(.85))
