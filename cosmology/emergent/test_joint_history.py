"""Independent check of the reflection-reduced update and stage comparison."""
import unittest
from . import joint_history as j
import numpy as np


class Joint(unittest.TestCase):
    def test_symmetric_update(self):
        for ell in (1,2,4):
            n = 24
            z,x = j.release(n,ell)
            xs = np.arange(-24*ell*n,24*ell*n)/n
            start = -.1*np.cos(np.pi*xs/(24*ell))
            stop = start*.95
            f = np.concatenate(
                (z[:,::-1,:0:-1],z[:,:,:-1]),axis=2)
            half = len(xs)//2
            j.h.prescribed(f,start,stop,n,2,0,f.copy())
            j.advance(z,np.r_[start[half:],start[0]],np.r_[stop[half:],stop[0]],n,2,0,z.copy())
            np.testing.assert_allclose(f[:,:,half:],z[:,:,:-1],atol=2.e-14,rtol=0.)
            np.testing.assert_allclose(f[:,:,0],z[:,:,-1],atol=2.e-14,rtol=0.)

    def test_log_mass_interpolation(self):
        src = j.c.initial(24,"base","low",0.,.5)
        src.phi[:] = np.expm1(.1*np.cos(np.pi*src.x/24))
        for ell in (1,2,4,8):
            z,x = j.release(24,ell)
            out = np.empty_like(x)
            j.space(src.phi,out,ell)
            np.testing.assert_allclose(np.log1p(out),.1*np.cos(np.pi*x/(24*ell)),atol=2.e-9,rtol=0.)

    def test_replay_boundary(self):
        signals,source,_,_,charge,_ = j.evolve(24,1,1,4)
        self.assertLess(float(np.max(abs(signals-source))),1.e-10)
        self.assertLess(charge,1.e-10)

    def test_exact_constant_ratio(self):
        t = np.arange(961)/4
        phi = np.array([t,.75*t])
        self.assertEqual(max(abs(v) for v in j.spatial.ratios(phi,t,t)),0.)

    def test_constant_ratio(self):
        t = np.arange(961)/4
        phi = np.array([t,.8*t])
        # Multiplication by .8 rounds each endpoint before differencing.
        # The quarter interval and the first reference increment are exact
        # multiples of the stored binary64 coefficient.
        ulp = np.spacing(phi[1])
        bound = 1.e6*(.5*(ulp[:-1]+ulp[1:])/(.8*.25)+4*np.finfo(float).eps)
        error = np.abs(j.spatial.ratios(phi,t,t))
        self.assertTrue(np.all(error<=bound))
