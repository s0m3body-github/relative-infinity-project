"""Regression obligations for the drive-order and current-assignment experiment."""
import unittest
import numpy as np
from . import weak, weak_series, rotor


class Response(unittest.TestCase):
    def setUp(self):
        self.x = np.arange(-8*64,8*64)/64
        t = self.x*np.pi/8
        self.y = (np.array([.3*np.exp(2j*t), .4*np.sin(t)+.1j]),
                  np.array([.2*np.cos(t), .7j*np.cos(t)-.3]),
                  .3*np.cos(t),.4*np.sin(2*t),.1*np.sin(t),.3*np.cos(t),
                  .4*np.sin(2*t),.3*np.cos(t)+.2)

    def test_signed_current(self):
        for fd in (False,True):
            for law in ("first","both","second"):
                m = weak.Current(64,len(self.x),1,law,.25,fd)
                y = self.y
                d = m.rhs(y)
                def h(t):
                    return m.totals(tuple(a+t*b for a,b in zip(y,d)))["H"]
                self.assertAlmostEqual((h(1e-5)-h(-1e-5))/2e-5,0.,delta=2e-8)
                z = (y[0][::-1],y[1][::-1],*y[2:6],np.pi-y[-2],-y[-1])
                alt = {"first":"second","second":"first","both":"both"}[law]
                other = weak.Current(64,len(self.x),1,alt,.25,fd)
                for v,w in zip(other.rhs(z),(d[0][::-1],d[1][::-1],*d[2:6],-d[-2],-d[-1])):
                    np.testing.assert_allclose(v,w,atol=2e-13)
                self.assertAlmostEqual(m.totals(y)["H"],other.totals(z)["H"])

    def test_polynomial(self):
        x = np.array([2.,-3.,5.])
        np.testing.assert_allclose(weak_series.mul(x,x),[4.,-12.,29.])

    def test_series_instantaneous(self):
        # A nonstationary input excites all tensor entries.
        u,v,f,_,_,_,phi,ell = self.y
        def coeff(a):
            return np.stack((a,.1*a,.35*a))
        u,v = coeff(u),coeff(v)
        phi = np.stack((phi*0+np.pi/2,phi,ell))
        vals = weak_series.overlap(u,v,phi)
        def poly(a,x):
            return a[0]+x*a[1]+x*x*a[2]
        for x in (-1.e-4,1.e-4):
            expected = rotor.coupling(poly(u,x),poly(v,x),poly(phi,x))
            for a,b in zip(vals,expected):
                np.testing.assert_allclose(poly(a,x),b,atol=5e-12,rtol=0)

    def test_interval_rejects_zero(self):
        self.assertIsNone(weak.interval((2.,.01),(.01,.01)))
        self.assertEqual(weak.interval((2.,.5),(1.,.5)),[1.,5.])
