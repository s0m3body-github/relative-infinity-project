"""Echo geometry, calibrated station rate and field motion."""
import unittest
from . import station_clock as r
import numpy as np


class Station(unittest.TestCase):
    def test_constant(self):
        t = np.arange(513)/4
        x = .00001*t*t
        for offset in (-8,8):
            a = r.fit(t,x,np.ones_like(t),offset,32)
            self.assertAlmostEqual(a,2.e-5,delta=1.e-11)

    def test_motion(self):
        t = np.arange(513)/4
        x = .0000001*t*t
        f = np.exp(.01*x)
        a = r.fit(t,x,f,-8,32)
        self.assertAlmostEqual(a/2.e-7,1.08,delta=.0002)

    def test_reflection(self):
        t = np.arange(513)/4
        x = .01*np.sin(.04*t)
        f = np.exp(.01*x)
        self.assertAlmostEqual(r.fit(t,x,f,-8,32),-r.fit(t,-x,f,8,32),delta=1.e-12)
