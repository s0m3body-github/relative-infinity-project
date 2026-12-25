"""Check a moving cut across a seam, explicit work and a known declining acceleration."""
import unittest
import numpy as np
from . import turn_flux as q


class Flux(unittest.TestCase):
    def test_slices(self):
        for x in (-48.02,-.04,47.97):
            i,edges = q.slice_fields(np.ones((9,96*8)),x,8)
            np.testing.assert_allclose(i[:,0],2*np.array(q.RADII))
            np.testing.assert_allclose(edges,1.)

    def test_energy(self):
        for mode in ("light","static","off"):
            a = q.r.p.launch("AB",mode,192,8,.03)
            q.r.step(a,8,7)
            f = q.fields(a,8)
            s = q.r.account(a,8)
            self.assertAlmostEqual(f[0].sum()/8,s["E"],11)
            self.assertAlmostEqual(f[1].sum()/8,s["P"],11)
            self.assertLess(float(np.max(abs(f[0]-f[3:7].sum(axis=0)))),1.e-12)
            if mode=="off":
                self.assertGreater(float(f[7].sum()),0.)
            else:
                self.assertEqual(float(f[7].sum()),0.)

    def test_motion(self):
        t = np.linspace(0.,2.,801)
        x = .5*t
        f = np.zeros((len(t),3,9))
        f[:,:,0] = 2*np.array(q.RADII)*(10+x[:,None])
        b = np.zeros((len(t),3,2,9))
        b[:,:,:,0] = 10+x[:,None,None]+np.array(q.RADII)[None,:,None]*np.array([-1,1])
        a = q.transport(t,x,f,b)
        np.testing.assert_allclose(a[-1,:,0],f[-1,:,0]-f[0,:,0],atol=1.e-10)

    def test_integral(self):
        from scipy.integrate import solve_ivp
        t = np.arange(0.,10.,.002)
        A = .03-.002*t
        f = lambda u,y:(y[1],(-.16+.03-.002*u)*y[0])
        R = solve_ivp(f,(0.,10.),[1.,.4],rtol=1.e-12,atol=1.e-13,t_eval=t).y[0]
        a = q.work(t,R,A,1.1)
        self.assertGreater(a["measured"],0.)
        self.assertAlmostEqual(a["measured"],a["predicted"],6)
        self.assertIsNone(q.work(t,R,A,3.))

    def test_time_units(self):
        t = np.arange(0.,480.,.25)
        b = np.log(np.cosh(t/384))
        T,X,A = q.physical(t,b,20+0*t,16)
        np.testing.assert_allclose(T,384*np.sinh(t/384),rtol=1.e-7)
        np.testing.assert_allclose(A,1/384**2/np.cosh(t/384)**4,atol=2.e-11)
