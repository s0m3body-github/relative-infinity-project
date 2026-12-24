import unittest
import numpy as np
from . import boost as b


class Lorentz(unittest.TestCase):
    def test_limit_and_velocity(self):
        for a,p in ((.3,.5),(.05,-.8)):
            f,v,t=b.band(a,p,np.ones(1))
            self.assertAlmostEqual(np.cos(f),np.cos(a)*np.cos(p),places=13)
            self.assertAlmostEqual(t,np.sqrt(1-v*v)*np.cos(p),places=13)
            for n in (2,4,8):
                freq,speed,rate=b.band(a,p,np.ones(n)/n)
                q=b.band(a/n,p/n,np.ones(1))
                np.testing.assert_allclose([freq,speed,rate],[n*q[0],q[1],q[2]],atol=2.e-14)
        # Ordinary boost of a rest mode fails on the fixed tick.
        self.assertLess(b.band(.3,.4,np.ones(1))[0],.5)

    def test_response(self):
        for n in b.STAGES:
            for name in b.PROFILES:
                w=b.weights(n,name)
                a=.27
                eps=.0001
                _,speed,_=b.band(a,eps,w)
                k=b.kernel(w)
                self.assertAlmostEqual(speed/eps,(1+b.delta(a,k))/a,delta=1.e-6)
                self.assertLessEqual(1+b.delta(a,k),a/n/np.tan(a/n)+1.e-14)
                self.assertAlmostEqual(b.angle(a/(1+b.delta(a,k)),k),a,places=13)
                self.assertAlmostEqual(b.slope(a,k),
                    ((a+eps)/(1+b.delta(a+eps,k))-(a-eps)/(1+b.delta(a-eps,k)))/(2*eps),delta=1.e-7)

    def test_regression(self):
        out=b.crossing(b.kernel(np.ones(1)))
        self.assertAlmostEqual(out["scale"],2.82664031e-7,delta=1.e-14)
        self.assertAlmostEqual(out["seconds"],1.99736e-31,delta=1.e-36)
        self.assertTrue(b.observations(0.,np.ones(1))["li"]["pass"])
        self.assertFalse(b.observations(.001,np.ones(1))["li"]["pass"])
        self.assertFalse(b.observations(0.,np.ones(1))["branches"]["phase"]["neutron"][-1]["pass"])
        with self.assertRaises(ValueError):b.reduce([])
