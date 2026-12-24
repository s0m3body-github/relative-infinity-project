"""Launch perturbations, interval validity, crossing and reversal diagnostics."""
import unittest
import numpy as np
from . import binding_order as q


class Perturb(unittest.TestCase):
    def test_limit(self):
        a = q.boost("AB",8,36,.0001,0.)
        b = q.u.split("AB",8,36,.0001)
        for k in ("z","h","v"):
            np.testing.assert_allclose(getattr(a,k),getattr(b,k),atol=2.e-10)

    def test_outward(self):
        for gap in (36,-36):
            a = q.boost("AB",16,gap,.0001,.01)
            Q = np.sum(abs(a.z)**2,axis=(1,2))/16
            np.testing.assert_allclose(Q,[2.4,3.4],atol=1.e-7)
            q.u.q.step(a,16,16)
            x,y = [q.u.read(a.z[i],16,i*gap)[0] for i in (0,1)]
            self.assertAlmostEqual(abs(y-x),36.02,delta=.001)

    def test_passage(self):
        t = np.arange(600.)
        period = q.observe(t,0*t,36-t*.08,t/8)
        self.assertLess(period["send"][-1],450)
        self.assertTrue(all(u>0 for u in period["local"]))

    def test_rest(self):
        t = np.arange(600.)
        r = q.observe(t,0*t,36+0*t,t/8)
        self.assertAlmostEqual(r["local"][0],4.5)
        self.assertAlmostEqual(r["long"][0],12.)
        self.assertTrue(all(abs(p)<1.e-9 for p in r["sequence"]))
