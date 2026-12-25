"""Right-angle symmetry and the unaligned current interaction."""
import unittest
import numpy as np
from . import rotor


class Orthogonal(unittest.TestCase):
    def test_reflection(self):
        def reflect(y):
            u,v,f,r,q,s,phi,ell = y
            return u[::-1],v[::-1],f,r,q,s,np.pi-phi,-ell

        n = 64
        t = 2*np.pi*np.arange(128)/128
        y = (np.array([.3*np.exp(2j*t), .4*np.sin(t)+.1j]),
             np.array([.2*np.cos(t), .7j*np.cos(t)-.3]),
             .3*np.cos(t),.4*np.sin(2*t),.1*np.sin(t),.3*np.cos(t),
             .4*np.sin(2*t),.3*np.cos(t)+.2)
        for fd in (True,False):
            model = rotor.Model(n,len(t),1,0.,fd)
            a = model.rhs(y)
            b = model.rhs(reflect(y))
            expected = (a[0][::-1],a[1][::-1],*a[2:6],-a[6],-a[7])
            for v,w in zip(b,expected):
                np.testing.assert_allclose(v,w,atol=2e-13)
            model = rotor.Model(n,len(t),1,1/3,fd)
            self.assertGreater(abs(model.rhs(y)[0][::-1]-model.rhs(reflect(y))[0]).max(),.001)

    def test_orthogonal_preparation(self):
        a,b = [rotor.bridge.coeff(j) for j in (8,24)]
        np.testing.assert_allclose(a[::-1],b,atol=1e-14)
        for c in (a,b):
            self.assertAlmostEqual(abs(np.vdot(c,rotor.basis(np.pi/2)(c))),0.)
