"""Conservation, reciprocity, detector extrema and the two-state limit."""
from math import pi, sqrt
import unittest

import numpy as np
from scipy.linalg import expm
from . import ladder as m
from ... import pulse


class Kicks(unittest.TestCase):
    def test_constant_generator(self):
        d = np.array([[-.5,.1,2.,5.]])
        t = .7
        a = np.eye(4,dtype=complex)
        h = np.diag(d[0])+.5*(np.eye(4,k=1)+np.eye(4,k=-1))
        exact = expm(-1j*t*h)
        for n in (100,200):
            result = m.evolve(np.repeat(d,4,axis=0),t/n,np.full(n,t/n),a)
            np.testing.assert_allclose(result,exact,atol=2.e-5*(100/n)**2)
            np.testing.assert_allclose(result@result.conj().T,a,atol=1.e-11)

    def test_original_doublet_resolution_failure(self):
        v = np.array([-1.,-.08,0.,.08,1.])
        a,b = pulse.pulse(v*.001,pi,60,512)
        z = m.kick(v,0,pi,60,0,512,0)
        error = abs(abs(z[:,1])**2-abs(b)**2)
        self.assertEqual(list(np.flatnonzero(error>4.e-6)),[0,4])
        self.assertAlmostEqual(max(error),1.44048001e-5,places=10)

    def test_doublet(self):
        v = np.array([-1.,-.08,0.,.08,1.])
        for angle,w in ((pi,60),(pi/2,30)):
            a,b = pulse.pulse(v*.001,angle,w,2048)
            z = m.kick(v,0,angle,w,0,2048,0)
            np.testing.assert_allclose(abs(z[:,1])**2,abs(b)**2,atol=4.e-6)
            np.testing.assert_allclose(abs(z[:,0])**2,abs(a)**2,atol=4.e-6)

    def test_full_reversal_and_leakage(self):
        v = np.array([-.31,.0,.31])
        x = m.kick(v,0,pi/2,30.,4,512,0)
        y = m.kick(v,0,pi/2,30.,4,512,1)
        np.testing.assert_allclose(x[:,5],y[:,4],atol=1.e-10)
        np.testing.assert_allclose(abs(x[:,4]),abs(y[::-1,5]),atol=1.e-10)
        self.assertTrue(np.all(abs(x[:,4])**2+abs(x[:,5])**2<1.))
        self.assertGreater(float(abs(x[1,5])**2),.4)

    def test_detector_extrema(self):
        d,g = .43,1.
        a,b = .4+.05j,.02-.03j
        phase = np.exp(1j*np.linspace(0,2*pi,100001))
        p = (d+(phase*a).real)/(g+(phase*b).real)
        self.assertAlmostEqual(m.contrast(d,g,a,b),np.ptp(p),places=8)
        self.assertAlmostEqual(m.contrast(.5,1.,.5,0.),1.)
        self.assertAlmostEqual(m.contrast(.5,1.,0.,0.),0.)

    def test_balanced_axis(self):
        a,b,c = 1/sqrt(2),-1j/sqrt(2),1/sqrt(2)
        d,s,x,y = m.ports(a,b,c)
        self.assertAlmostEqual(d,.5)
        self.assertAlmostEqual(s,1.)
        self.assertAlmostEqual(x,.5)
        self.assertAlmostEqual(abs(y),0.)
