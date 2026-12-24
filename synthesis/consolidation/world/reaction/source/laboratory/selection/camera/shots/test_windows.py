"""Regression controls for opposite-port leakage and gain inversion."""
import unittest
import numpy as np
from . import windows as w


class Windows(unittest.TestCase):
    def test_limit_with_no_leakage(self):
        v = np.array([-.1,.1])
        q = w.envelope(v,np.full(2,.25),np.zeros(2),60,32)
        self.assertAlmostEqual(q["total"],0.)
        self.assertGreater(q["lower"],.98)
        self.assertLessEqual(q["lower"],1.)

    def test_negative_wing(self):
        v = np.array([-1.,-.1,.1,1.])
        z = np.array([-.01,.18,.18,.01])
        g = np.array([.002,.01,-.01,-.002])
        q = w.envelope(v,z,g,90,16)
        for t in np.linspace(-3.5,0.,91):
            e = np.exp(1j*w.b.phase(90,1.-t)*v)
            self.assertGreaterEqual(2*abs(e@z),q["lower"])
            self.assertLessEqual(abs(e@g),q["total"])
            e = np.exp(1j*w.b.phase(90,-50.-t)*v)
            self.assertLessEqual(abs(e@z),q["off_slow"])
            self.assertLessEqual(abs(e@g),q["off_total"])

    def test_gain(self):
        for d in (.4,.5,.65):
            for gain in (.8,1.,1.4):
                t = gain*d/(1+(gain-1)*d)
                self.assertAlmostEqual(w.gain(t,d),gain)
        self.assertAlmostEqual(w.gain(.5,.4),1.5)

    def test_recorded_camera(self):
        src = w.p.source(2.,"lo")
        a = w.components(src,90,4,16)
        self.assertAlmostEqual(a["amplitude"],w.p.coherent(*src,90,*w.p.CUTS[4])["amp"])
        self.assertLess(a["off_slow"],.05)
