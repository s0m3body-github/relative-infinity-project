"""Direct sums, pulse reversal and strict separation of calibration and targets."""
import unittest
import numpy as np
from .. import length
from . import exchange as e


class Exchange(unittest.TestCase):
    def test_covariance(self):
        for a,b in [(0.,0.),(.94,.91),(.63+.5j,.83-.2j),(1.,1.),(.99999,.99999)]:
            for n in (1,3,12):
                z = [a]*(n-1)+[b]*n
                cov = np.eye(2*n)
                for i in range(len(cov)):
                    for j in range(i+1,len(cov)):
                        cov[i,j] = cov[j,i] = np.prod(z[i:j]).real
                va,aa = e.leg(n,np.asarray(a+0j))
                vb,bb = e.leg(n,np.asarray(b+0j))
                self.assertAlmostEqual(va,cov[:n,:n].sum(),places=6)
                for sign in (-1,1):
                    y = np.array([1]*n+[sign]*n)
                    self.assertAlmostEqual(y@cov@y,va+vb+2*sign*(aa*b*bb).real,places=6)

    def test_cancellation(self):
        n = np.array([1,1000,5000])
        basis = np.array([0.,1.],complex)
        plus,minus = e.kernel(n,basis,"double","idle",np.array([0.]))
        np.testing.assert_allclose(plus[0,:,1],0.,atol=1.e-6)
        np.testing.assert_allclose(minus[0,:,1],(2*n)**2)
        np.testing.assert_allclose(plus[0,:,0],2*n)

    def test_null_mechanisms(self):
        n = np.array([1,55,1000,5000])
        for mode in ("relax","rotate","mixed"):
            z = e.basis(mode,6)
            for timing in ("single","double"):
                target = e.kernel(n,z,timing,"idle",np.array([0.]))
                for law in e.LAWS:
                    result = e.kernel(n,z,timing,law,np.array([0.,.75]))
                    for a,b in zip(target,result):
                        np.testing.assert_allclose(a[0],b[0],atol=1.e-7,rtol=1.e-10)
                        self.assertGreaterEqual(b.min(),0.)

    def test_length(self):
        for true in (0.,.02,.12,.8):
            for mode in ("component","length"):
                sigma = .031
                s = sigma if mode=="component" else length.sigma(true,sigma)
                expected = length.moments(true,s)[0]
                self.assertAlmostEqual(expected,float(e.display(true,sigma,mode)),places=5)
        self.assertAlmostEqual(e.display(.5,.3,"raw"),.5)

    def test_holdout(self):
        for split in ("short","interleaved","opposite"):
            n,y,u = e.measurements("wL",1.)
            keep = e.training(n,split)
            self.assertFalse(keep[:,n==1000].any())
            self.assertFalse(keep[:,n==3500].any())
            self.assertFalse(keep[:,n==5000].any())
            self.assertTrue(keep.sum()>=4)
            self.assertTrue(np.all(u>0))
