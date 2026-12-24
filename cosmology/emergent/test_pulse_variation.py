"""Independent coefficient, phase and derivative controls."""
import unittest
import numpy as np
from . import pulse_variation as v


class Variation(unittest.TestCase):
    def test_expansion(self):
        # Taylor coefficients of the complete rotating reaction at one point.
        u,vv = .32+.03j,.32-.03j
        a,b,c,d = .31j,.27+.1j,-.17j,.52+.2j
        w,f = .81,.4
        def exact(B):
            x = u+B*a+B*B*c
            y = vv+B*b+B*B*d
            return -1j*((1+B*f)*(y-w*x)-abs(y)**2*x)
        r,s = v.reaction(u,vv,a,b,c,d,w,f)
        h = .0001
        self.assertAlmostEqual(r,(exact(h)-exact(-h))/(2*h),delta=1.e-8)
        self.assertAlmostEqual(s,(exact(h)+exact(-h)-2*exact(0))/(2*h*h),delta=1.e-8)

    def test_derivative(self):
        n = 8
        x = np.arange(64*n)/n
        z = np.exp(1j*2*np.pi*x/64)
        states = np.stack([z,2*z])
        out = np.empty_like(states)
        v.rhs(np.zeros_like(z),states,0.,0.,v.weights(n),out)
        self.assertLess(max(abs(out[0]+1j*(2*np.pi/64*z+z[np.arange(len(z))*-1]))),2.e-12)

    def test_log_phase(self):
        a,b = 1.+.4j,.3-.9j
        q = v.phase(1.,a,b,1.)
        self.assertAlmostEqual(q[0],-.4)
        self.assertAlmostEqual(q[1],1.3)

    def test_shortest_mode(self):
        x = (-1.)**np.arange(128)
        out = np.empty((2,len(x)),complex)
        for strength in (0.,.5,1.):
            v.rhs(np.zeros(len(x),complex),np.stack([x,x]).astype(complex),
                  0.,0.,v.weights(8,strength),out)
            np.testing.assert_allclose(out[0].real,-8*strength*x,atol=2.e-13)

    def test_long_charge(self):
        _,_,checks = v.pair(512,'hump',96,8,1,128)
        self.assertLess(float(np.max(checks)),1.e-5)

    def test_earlier_control(self):
        # Original finite amplitude and split-step errors both remain here.
        trace,_,_ = v.pair(32,'wave',384,8,1,0)
        self.assertAlmostEqual(trace[0,0],-.0009316127,delta=2.e-6)
        self.assertAlmostEqual(trace[1,0],-.00001736459,delta=5.e-8)
