"""Finite-volume accounting including both rotation of positions and components."""
import unittest
import numpy as np
from . import current as f
from .. import local as l


class Flux(unittest.TestCase):
    def test_operator(self):
        n = 24
        rng = np.random.default_rng(411)
        x,y = rng.normal(size=(2,10,n,n,n))
        inner = np.s_[:,7:-7,7:-7,7:-7]
        beta = f.METRIC[:,None,None,None]
        for rule in ("pair","four"):
            op = f.Meter(n,"skew",rule)
            a,g,s = op.fields(x)
            ref = np.moveaxis(l.lap(np.moveaxis(x,0,-1)),-1,0)
            np.testing.assert_allclose(a,ref,rtol=1.e-12,atol=2.e-11)
            b,h,t = op.fields(y)
            for u,v in ((g,h),(s,t)):
                self.assertLess(abs(np.sum(beta*(u*y+x*v))),1.e-9)
            np.testing.assert_allclose(op.fields(a)[1][inner],op.fields(g)[0][inner],
                                       rtol=1.e-11,atol=1.e-10)

    def test_direction(self):
        # Rotating f=x about z gives +y. Rotating xx-yy gives twice xy.
        n = 24
        x = np.zeros((10,n,n,n))
        x[0] = (np.arange(n)-n//2)[:,None,None]
        x[1],x[4],x[5] = 1.,1.,-1.
        _,g,s = f.Meter(n,"axis","pair").fields(x)
        np.testing.assert_allclose(g[0,12,8:16,12],np.arange(-4,4)*.5,atol=1.e-13)
        np.testing.assert_allclose(s[2],.5,atol=1.e-13)
        np.testing.assert_allclose(s[7],1.,atol=1.e-13)

    def test_links(self):
        n = 24
        op = f.Meter(n,"face","pair")
        rng = np.random.default_rng(150)
        u,v,w = rng.normal(size=(3,10,n,n,n))
        lu,gu,su = op.fields(u)
        lv,gv,sv = op.fields(v)
        r,dt = 4,.02
        raw = op.cut(r,dt,u,v,w,(lu,gu,su),(lv,gv,sv))
        inside = np.ones_like(u,dtype=bool)
        for i,k in enumerate(np.ogrid[:n,:n,:n]):
            inside &= abs(k-n//2+f.OFFSETS[:,i,None,None,None])<=r
        b = f.METRIC[:,None,None,None]*inside
        def total(z):
            return float(np.sum(b*z))
        def flux(z):
            return total(z*lu-u*op.fields(z)[0])/2
        expected = [total(((u-v)/dt)**2+(u*lv+v*lu)/2),
                    total((gv*u-v*gu)/(2*dt)),total((sv*u-v*su)/(2*dt)),
                    flux((w-v)/dt),flux(gu),flux(su)]
        np.testing.assert_allclose(raw,expected,rtol=1.e-11,atol=1.e-8)

    def test_conservation(self):
        from . import release
        for normal,launch in (("axis","positive"),("skew","tilted_rest"),("body","reverse")):
            z = release.run(32,16,"product","pair",normal,"clock",0,launch,"pair")
            for label,error in z["error"].items():
                self.assertLess(error,1.e-10,label)
            if launch=="positive":
                self.assertGreater(z["peak"]["out_J"],1.e-5)
                self.assertGreater(z["peak"]["no_spin"],1.e-5)
