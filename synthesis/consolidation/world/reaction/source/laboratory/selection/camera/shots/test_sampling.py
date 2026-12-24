"""Checks on the sampling law and preservation of the observed controls."""
import unittest
import numpy as np
from . import sampling as s


class TwentyShots(unittest.TestCase):
    def test_population_and_fourth_moment(self):
        for c in (0.,.285,1.):
            for w in (0.,.03):
                y = s.signal(np.array([[.4,c/2,0.,0.,0.]]),np.linspace(0,2*np.pi,128,endpoint=False))
                mean,var = s.moments(y,w)
                u = c*c/8+w*w
                fourth = 3*c**4/128+6*c*c/8*w*w+3*w**4
                self.assertAlmostEqual(mean[0],8*u,places=13)
                self.assertAlmostEqual(var[0],64*(fourth-17/19*u*u)/20,places=13)

    def test_ratio_terms(self):
        p = np.array([[.6,.15,-.09,.12,-.07]])
        np.testing.assert_allclose(s.signal(p,np.array([0.,np.pi/2,np.pi]))[0],
                                   [.75/1.12,.69/1.07,.45/.88],atol=1.e-12)

    def test_exact_delays_and_amplitudes(self):
        for n in ("30","60","90"):
            x,baseline,mask = s.observations(n)
            self.assertEqual(len(x),8 if n=="90" else 11)
            self.assertEqual(sum(mask),len(x)-2)
            self.assertTrue(np.all(baseline["box"]>0))
            for model in s.MODELS:
                z = s.response(n,model,"0")
                self.assertEqual(z.shape,(len(x),5))
                y = s.signal(z,np.linspace(0,2*np.pi,512,endpoint=False))
                r,v = s.moments(y,s.INFO[n]["grey"]["sample"])
                self.assertTrue(np.all(v>0.))
                if model in s.OPTIONS:
                    entry = s.pick(n,model,"0")
                    np.testing.assert_allclose(r,np.square(entry["scatter"]),rtol=1.e-11)
                else:
                    self.assertAlmostEqual(np.ptp(y[x==0]),s.OBS[n]["contrast"]["value"],places=12)

    def test_frozen_mismatch(self):
        x,y,_ = s.observations("30")
        self.assertAlmostEqual(y["trace"][x==-15][0]-y["box"][x==-15][0],.01380288,places=7)
        x,y,_ = s.observations("90")
        self.assertAlmostEqual(y["box"][x==1][0],.23815074,places=7)
        self.assertAlmostEqual(y["box"][x==0][0],.26607420,places=7)

    def test_normal_variance(self):
        u,v = s.moments(np.full((1,64),.5),.03)
        self.assertAlmostEqual(v[0]/u[0]**2,2/19,places=13)
