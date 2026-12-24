"""Source sign, optical clock, energy and autonomous release controls."""
import unittest
import numpy as np
from . import log_release as r


class Release(unittest.TestCase):
    def test_reversal(self):
        z,f,v,g,w = r.prepare("AB",1,"B",24,"ready")
        keep = [x.copy() for x in (z,f,v)]
        r.update(z,f,v,24,g,w,40)
        r.update(z,f,v,24,g,w,-40)
        for x,y in zip((z,f,v),keep):
            np.testing.assert_allclose(x,y,atol=2.e-12,rtol=0)

    def test_empty(self):
        z,f,v,g,w = r.prepare("AB",1,"none",24,"ready")
        r.update(z,f,v,24,g,w,240)
        np.testing.assert_allclose(f,r.OFFSET*np.cos(w*10),atol=2.e-8,rtol=0)

    def test_charge_energy(self):
        errors = []
        for n in (12,24,48):
            z,f,v,g,w = r.prepare("AC",1,"B",n,"ready")
            E = r.energy(z,f,v,n,g,w)
            q = np.sum(abs(z)**2,axis=(1,2))
            r.update(z,f,v,n,g,w,5*n)
            np.testing.assert_allclose(q,np.sum(abs(z)**2,axis=(1,2)),rtol=2.e-12)
            errors.append(abs(r.energy(z,f,v,n,g,w)-E))
        self.assertLess(errors[-1],.2*errors[0])

    def test_source(self):
        z,f,v,g,w = r.prepare("AB",1,"B",48,"plain")
        f[:] = 0.
        r.update(z,f,v,48,g,w,1)
        self.assertLess(float(np.mean(v)),0.)

    def test_constant_apparatus(self):
        t = np.arange(641)/4
        a = r.measure(np.array([.8*t,.3*t]),t,1)
        for name in ("line","interval","growth"):
            self.assertAlmostEqual(a[name],0.,places=10)
