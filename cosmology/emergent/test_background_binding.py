"""Independent event and centre checks."""
import unittest
from . import background_binding as u
import numpy as np


class Background(unittest.TestCase):
    def test_motion(self):
        t = np.arange(577.)
        x = .02*t
        # The receiver and emitter have identical uniform drift.
        y = u.echo(t,x,t,96)
        self.assertAlmostEqual(y[0],96/(1-.02**2),places=9)
        self.assertLess(float(np.ptp(y)),1.e-9)

    def test_mark(self):
        a = u.split("XY",8,-36,.00003)
        for i,k in enumerate((0.,-36.)):
            c,p,w = u.read(a.z[i],8,k)
            self.assertAlmostEqual(c,k,delta=1.e-8)
            self.assertAlmostEqual(p,k,delta=1.e-8)
            self.assertGreater(w.real,0.)

    def test_controls(self):
        a = u.split("AB",8,48,0.)
        u.q.step(a,8,32)
        self.assertAlmostEqual(float(np.mean(a.h[1])),u.q.free("rolling",4.),delta=1.e-8)
