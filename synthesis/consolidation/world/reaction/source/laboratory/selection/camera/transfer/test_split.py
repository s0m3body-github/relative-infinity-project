"""Known silhouettes, pulse calibration and the surviving-fraction inequalities."""
from math import exp, sqrt
import unittest
import numpy as np
from . import split as s


class Splitting(unittest.TestCase):
    def test_sheared_peaks(self):
        y,x = np.indices((1951,320))
        for sig,tilt in [(11.,.004), (5.5,-.009)]:
            h = (1750-y)/1660
            ink = (h<=0) | (h<=np.exp(-.5*((x-160-tilt*y)/sig)**2))
            _,w = s.peak(ink,0,15,0)
            self.assertAlmostEqual(w["rms"],sig,delta=.14)
            self.assertAlmostEqual(w["height"],1660,delta=2.)

    def test_blur_and_ratios(self):
        a,b = 1.1,.4
        r = .55
        observed = sqrt(((a*r)**2+b*b)/(a*a+b*b))
        self.assertAlmostEqual(s.intrinsic(observed,b/sqrt(a*a+b*b)),r)
        self.assertIsNone(s.intrinsic(.45,.5))
        self.assertAlmostEqual(s.gauss(2,r,75),1.)
        self.assertAlmostEqual(s.gauss(90,1.,75),exp(-88/75))

    def test_power_mean_and_selection(self):
        for q in [np.array([.97,.97]),np.linspace(0,1,51),np.array([.45,.99])]:
            r = np.mean(q**44)
            observed = np.mean(q**89)/np.mean(q)
            self.assertGreaterEqual(observed+1.e-13,r*r)
            if np.ptp(q)==0:
                self.assertAlmostEqual(observed,r*r)

    def test_zero_detuning_and_narrowing(self):
        d = s.transfer(2.,"lo")
        self.assertAlmostEqual(d["peak"],1.,places=9)
        self.assertLess(d["area"],1.)
        self.assertLess(d["rms"],1.)
        self.assertGreater(d["images"]["1.04/0.36"]["rms"],d["rms"])
        self.assertLess(d["images"]["1.04/0.36"]["peak"],1.)

    def test_unresolved_edge(self):
        z = s.render(48,130,15)["edges"]["-1"]
        self.assertTrue(z["wide"]["unresolved"] or z["narrow"]["unresolved"])
        self.assertGreater(z["width"],0.)
        self.assertLess(z["width"],1.)

    def test_real_image_order(self):
        a = s.render(128,65,15)
        self.assertLess(a["width"],1.)
        self.assertGreater(a["height"],.75)
        self.assertLess(a["height"],1.25)
        self.assertGreater(a["separation"],8800)
        self.assertLess(a["separation"],9600)
