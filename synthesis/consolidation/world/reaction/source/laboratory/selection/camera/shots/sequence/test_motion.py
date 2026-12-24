"""Bounded error controls for a drifting sinusoid viewed through a ratio."""
from math import pi
import unittest
import numpy as np
from . import motion as m


class Carrier(unittest.TestCase):
    def test_constant_rate(self):
        for drift in np.linspace(-pi,pi,57):
            y = .4+.35*np.sin(.18+drift*np.arange(18))
            self.assertLess(m.defect(y)["distance"],1.e-12)

    def test_deterministic_bound(self):
        rng = np.random.default_rng(12881)
        for _ in range(50):
            delta = rng.normal(0,.27,17)
            err = rng.normal(0,.02,18)
            drift = rng.uniform(-pi,pi)
            phi = 1.8+drift*np.arange(18)+np.cumsum(np.r_[0.,delta])
            x = .5+.5*np.cos(phi)
            y = 1.08*x/(1+.08*x)+err
            limit = np.linalg.norm(delta)/2+np.linalg.norm(err)+np.sqrt(18)*m.distortion(1.08,0.)
            self.assertLessEqual(m.defect(y)["distance"],limit)

    def test_kernel(self):
        theta = np.linspace(-pi,pi,257)
        for s in (.13,.7,1.,2.,4.,8.):
            r = sum(np.sqrt(2*pi)/s*np.exp(-.5*((theta+2*pi*j)/s)**2) for j in range(-20,21))
            self.assertLessEqual(max(r),m.kernel(s)+1.e-12)
        self.assertAlmostEqual(m.kernel(10.),1.)

    def test_higher_order_bound(self):
        for n in ("60","90"):
            self.assertGreater(m.bound(n,0.),.99)
            self.assertAlmostEqual(m.bound(n,15.),m.P0[n])
            self.assertGreater(m.bound(n,1.3),m.bound(n,2.4))
            self.assertAlmostEqual(m.bound(n,m.cap(n,.005)),.005,places=10)

    def test_minimum_distance(self):
        y = np.array(m.o.OLD["shots"]["2"][1]["p"])
        q = m.defect(y)
        c = q["cosine"]
        r = (y[:-2]+y[2:]-2*c*y[1:-1])/(2+2*abs(c))
        self.assertAlmostEqual(np.linalg.norm(r-r.mean()),q["distance"])
        self.assertGreater(q["distance"],.1)
