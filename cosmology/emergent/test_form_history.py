"""Independent static response and normalization tests."""
import numpy as np
import unittest
from . import form_history as h


class History(unittest.TestCase):
    def test_form(self):
        for a in (.6,.85,h.m.MATCH):
            k = np.array([0.,.01,.5,h.KSTAR,1.,2.,8.,60.])
            np.testing.assert_allclose(h.chi(a,k),[h.m.form(a,x) for x in k],atol=2.e-13,rtol=0.)
            self.assertTrue(np.all(np.isfinite(h.chi(a,np.array([400.,1000.])))))

    def test_one_mode(self):
        x = np.arange(128)*2*np.pi/128
        c = h.cosines(1.2+.001*np.cos(5*x))
        for ell in (1,4,16):
            vals = h.read(c,np.arange(len(c)),1.201,ell)
            expected = [1.2+.001*h.m.form(a,5/(ell*1.201)) for a in (.60,.85)]
            np.testing.assert_allclose(vals[:2],expected,atol=1.e-14,rtol=0.)
            self.assertLess(abs(vals[2]+vals[3]-expected[1]+expected[0]),2.e-15)

    def test_additivity(self):
        t = np.arange(400)/4
        low,high = .01*np.cos(t),-.003*np.sin(t)
        y = 1+.08*np.sin(t)
        r = np.stack((y,y+low+high,low,high))
        phi = h.sp.phase(r,t)
        window = np.arange(40)*2
        bands = h.split(phi,t,window)
        obs = h.sp.ratios(phi[:2],t,window)
        np.testing.assert_allclose(sum(bands),obs,atol=5.e-8,rtol=0.)

    def test_flat(self):
        v = h.read(h.cosines(np.full(128,1.15)),np.arange(65),1.15,32)
        np.testing.assert_allclose(v,(1.15,1.15,0.,0.),atol=1.e-14,rtol=0.)
