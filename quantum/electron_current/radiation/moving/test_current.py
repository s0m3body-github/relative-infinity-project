"""Tests to run on the scheduler with the two regularized observables."""
import unittest
from math import pi
import numpy as np
from . import current as c


class MatchedCurrent(unittest.TestCase):
    def test_derivative_and_boundary(self):
        for weight in c.WEIGHTS:
            h = .25
            q = np.linspace(0,pi/h,41)
            k,b,d,f = c.symbol(q,h,weight)
            self.assertAlmostEqual(d[-1],0.,delta=1.e-13)
            self.assertEqual(f[0],1.)
            self.assertTrue(np.all(b>=0))
            p = c.symbol(q+1.e-5,h,weight)
            m = c.symbol(q-1.e-5,h,weight)
            np.testing.assert_allclose((p[0]-m[0])/2.e-5,b,atol=2.e-9)
            np.testing.assert_allclose((p[2]-m[2])/2.e-5,f,atol=2.e-9)

    def test_forward_overlap(self):
        for c0 in c.WEIGHTS:
            for h in (1.,1/64):
                x = .75
                w = c.polar(x,h,c0,112)
                self.assertGreater(w,.5)
                self.assertAlmostEqual(w,c.cartesian(x,h,c0,144),delta=1.e-9)
                F,A,B = c.shifted(x,h,c0,128,1.e-4)
                np.testing.assert_allclose([F,A,B],[w*x,w*x*x,-w*x*x],atol=1.e-6,rtol=0)

    def test_flight_reference(self):
        for z in (1,2):
            for h in (1.,c.f.BOHR):
                v = c.radiation(z,.6,1,h,0.,64)
                self.assertAlmostEqual(v,c.f.integrate(z,.6,1,h,64,"K")["moving"],delta=2.e-10)
