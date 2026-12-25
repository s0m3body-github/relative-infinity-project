"""Local equations, coupled invariants and the limits of phase calibration."""
import unittest
import numpy as np
from . import local, rotor, rotor_score as score


class Dynamics(unittest.TestCase):
    def setUp(self):
        self.n = 64
        x = np.arange(-8*self.n,8*self.n)/self.n
        t = x*np.pi/8
        self.wave = (np.array([.3*np.exp(2j*t), .4*np.sin(t)+.1j]),
                     np.array([.2*np.cos(t), .7j*np.cos(t)-.3]),
                     .3*np.cos(t),.4*np.sin(2*t),.1*np.sin(t),.3*np.cos(t),
                     .4*np.sin(2*t),.3*np.cos(t)+.2)
        self.ops = rotor.Model(self.n,len(x),16,1/3,False)

    def test_covariance(self):
        u,v,*rest = self.wave
        z = np.array([[1],[-1]])
        a,b = self.ops.rhs(self.wave)[:2]
        changed = (u*z,v*z,*rest[:-2],rest[-2]+np.pi,rest[-1])
        transformed = (a*z,b*z,*self.ops.rhs(self.wave)[2:])
        for actual, expected in zip(self.ops.rhs(changed),transformed):
            np.testing.assert_allclose(actual,expected,atol=2e-13)

    def test_balance(self):
        dy = self.ops.rhs(self.wave)
        self.assertGreater(np.max(abs(dy[-1])),.001)
        def totals(h):
            return self.ops.totals(tuple(a+h*b for a,b in zip(self.wave,dy)))
        a,b = totals(1e-5),totals(-1e-5)
        for key in ("H","P","charge","joint"):
            self.assertAlmostEqual((a[key]-b[key])/2e-5,0,delta=2e-8,msg=key)
        self.assertAlmostEqual((a["rotor"]-b["rotor"])/2e-5,
                               16*np.sum(self.wave[-1]*dy[-1])/self.n,delta=2e-8)

    def test_methods(self):
        alt = rotor.Model(self.n,len(self.wave[-1]),16,1/3,True)
        for rate,other in zip(self.ops.rhs(self.wave),alt.rhs(self.wave)):
            np.testing.assert_allclose(rate,other,atol=2e-8)
        y = self.wave[:6]
        ref = local.Fourier(len(y[-1]),self.n,selective=True).rhs(y,.5,1.,1.5,1.,1/3)
        for rate,old in zip(self.ops.rhs((*y,0*y[-1],0*y[-1]))[:6],ref):
            np.testing.assert_allclose(rate,old,atol=1e-13)

    def test_reset_keeps_reference_only(self):
        angle,ell = self.wave[-2:]
        a,l = rotor.coast(angle,ell,16,24)
        np.testing.assert_allclose(a,angle+384*ell)
        np.testing.assert_array_equal(l,ell)
        np.testing.assert_array_equal(self.wave[-2],angle)

    def test_joint_separation(self):
        d = np.zeros((49,2))
        a,b = d.copy(),d.copy()
        a[19,1],b[24,0] = 4e-6, -5e-6
        self.assertEqual(score.compare([(a,0.)],[(b,0.)])["first"],2.375)
        self.assertIsNone(score.compare([(a,0.),(d,0.)],[(b,0.),(d,0.)])["first"])
        self.assertIsNone(score.compare([(a,1e-6)],[(d,1e-6)])["first"])

    def test_unresolved_crossing(self):
        self.assertEqual(score.crossing([0.,.5,.9],.5,.05,0),
                         dict(possible=.125,definite=.25))
        self.assertEqual(score.crossing([.2,.3],.5,.05,6),
                         dict(possible=None,definite=None))
