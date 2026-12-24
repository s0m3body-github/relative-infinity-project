"""Centred source, adjoint forces and short-lag controls for the additional drives."""
from fractions import Fraction as F
import unittest
import numpy as np
from . import placement as p


class Transfer(unittest.TestCase):
    def test_exact_moments(self):
        for sites in (2,4,6,8):
            w = p.taps(sites)
            self.assertEqual(len(w),sites)
            self.assertEqual(w,{1-k:v for k,v in w.items()})
            for j in range(sites):
                self.assertEqual(sum(v*k**j for k,v in w.items()),F(1,2)**j)

    def test_native_shapes(self):
        x = np.random.default_rng(42).normal(size=(20,20,20))
        for sites,pl in ((2,"pair"),(4,"four")):
            expected = p.s.l.shift(p.s.l.shift(x,0,pl),1,pl)
            np.testing.assert_allclose(p.shift(x,sites),expected,rtol=0.,atol=2.e-15)

    def test_actual_channels(self):
        for shape in ("sphere","product"):
            for count in (2,4,6,8):
                # Unit physical side for this independent adjoint check.
                n,w = 48,16
                f = p.s.t.density(n,w,shape)
                z = p.shift(f,count)
                full = np.zeros((n,n,n,6,1))
                full[:,:,:,3,0] = z/np.sqrt(2.)
                B = p.s.l.divergence(full,True)
                A = p.s.l.divergence(B,False)
                def act(x):
                    return 2*x-p.s.l.lap(x)/(n*p.s.c.TIMES["clock"])**2
                def power(a,b,s):
                    return (np.vdot(A,a)/2-2*np.vdot(B,p.s.l.lap(b))
                            +np.vdot(z,p.s.l.lap(p.s.l.lap(s))))
                projected = p.pattern(n,n,w,shape)[count]
                lam = p.s.t.modes(n,w,shape,"four",p.s.c.ALPHA)[0]
                direct = np.array([power(A,B,z),power(act(A),act(B),act(z))])
                modes = np.array([sum(projected),projected@(2-lam/(n*p.s.c.TIMES["clock"])**2)])
                np.testing.assert_allclose(modes,2*np.pi*n**3*direct,rtol=1.e-10,atol=1.e-7)

    def test_archive(self):
        row = p.run("32-clock")
        self.assertLess(max(row["errors"].values()),1.e-10)
