"""Stationary matter must reduce to the exact isolated family at zero load."""
import unittest
import numpy as np
from . import carrier as c, dressed as d


class Prepared(unittest.TestCase):
    def test_decoupled(self):
        for eta in (0.,1.):
            a = (.60,.85)
            b = -.04
            s,w,err = d.prepare(a,eta,0.,128,24,b,1.e-8)
            self.assertLess(err,1.01e-8)
            for i,v in enumerate(a):
                exact = c.profile(s.x,v,1.+b,1.+eta*b)
                self.assertLess(np.max(abs(exact-s.z[i])),1.e-7)
                self.assertAlmostEqual(w[i],(1+b)*np.cos(v*(1.+eta*b)),delta=1.e-8)

    def test_source_on_both_branches(self):
        for a in ((.60,),(.60,.85)):
            s,w,err = d.prepare(a,0.,.5,128,24,0.,1.e-8)
            self.assertTrue(np.all(s.phi<0.))
            self.assertLess(err,1.01e-8)
            self.assertTrue(np.all(w>0.))
            np.testing.assert_allclose(c.charge(s)[:len(a)],4*np.array(a),atol=2.e-7,rtol=0.)
            # Periodicity gives Omega^2 integral(h) = -kappa integral(S).
            self.assertLess(abs(s.phi.sum()+.5*d.source(s).sum())/s.n,1.e-6)

    def test_window_endpoints(self):
        x = np.arange(-64*24,64*24)/24
        self.assertAlmostEqual(d.window(2.+x,24,16),64.,places=10)
        self.assertAlmostEqual(d.window(x,24,8),0.,places=10)

    def test_constant_background_derivative(self):
        out = d.static((.6,),0.,.5,128,.001,1.e-8)
        self.assertLess(abs(out["identity"]),1.e-6)
