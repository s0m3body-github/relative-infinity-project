"""Restrictions of the autonomous field and the clock and ruler controls."""
import unittest
from math import cos, sin
import numpy as np
from . import carrier as c


class Carrier(unittest.TestCase):
    def test_scaled_stationary_wave(self):
        for phi,eta,v in ((0.,0.,1.),(-.1,1.,1.),(.1,0.,.8)):
            mass,strength = 1+phi,1+eta*phi
            a = .60*strength/v
            x = np.arange(-96*96,96*96)/96
            z = c.profile(x,.60,mass,strength,v)
            self.assertAlmostEqual(float(np.sum(abs(z)**2)/96),2.4,places=11)
            rho = np.sum(abs(z)**2,axis=0)
            width = 2.4/rho[len(x)//2]
            self.assertAlmostEqual(width*mass*cos(a),v*a*cos(a)/(1-cos(a)),places=11)
            dx = c.motion.derivative(z,1/96)
            rhs = -1j*v*dx*np.array([[1.],[-1.]])+mass*z[::-1]-strength*abs(z[::-1])**2*z
            self.assertLess(float(np.max(abs(rhs-mass*cos(a)*z))),1.e-10)
            en = c.motion.fields(z,1/96,0.,mass/v,strength/v)["E"]
            self.assertAlmostEqual(float(v*en.sum()/96),4*v*mass*sin(a)/strength,places=9)

    def test_original_step_and_both_charges(self):
        s = c.initial(24,"base","fixed",0.,0.)
        ref = c.motion.stepper(24,0.)
        target = np.stack([ref(w) for w in s.z])
        c.advance(s,1)
        np.testing.assert_allclose(s.z,target,atol=2.e-15,rtol=0.)
        np.testing.assert_allclose(c.charge(s),[2.4,3.4],atol=2.e-10,rtol=0.)

    def test_empty_homogeneous_scalar_and_sign_of_source(self):
        s = c.initial(24,"base","low",0.,.5)
        s.z.fill(0.)
        c.advance(s,24*8)
        self.assertAlmostEqual(float(s.phi[0]),-.1*cos(c.OMEGA*8),delta=1.e-8)
        self.assertEqual(float(np.ptp(s.phi)),0.)
        quiet = c.initial(24,"base","rest",0.,.5)
        c.advance(quiet,1)
        self.assertLess(quiet.pi[len(quiet.pi)//2],0.)

    def test_reversible_full_update(self):
        for mode in ("rest","low","high","gradient"):
            s = c.initial(24,"base",mode,1.,.5)
            old = [x.copy() for x in (s.z,s.phi,s.pi)]
            c.advance(s,240)
            c.advance(s,-240)
            for x,y in zip((s.z,s.phi,s.pi),old):
                np.testing.assert_allclose(x,y,atol=5.e-12,rtol=0.)

    def test_no_phantom_clock(self):
        with self.assertRaises(ValueError):
            c.profile(np.arange(4),.85,1.,2.,1.)
        with self.assertRaises(ValueError):
            c.profile(np.arange(4),.6,-1.,1.,1.)

    def test_records(self):
        t = np.arange(0.,240.25,.25)
        phase = np.stack((.75*t,.5*t))
        record = c.receiver(t,phase,c.LENGTH)
        for tag in ("first","last"):
            for z in record[tag]:
                self.assertAlmostEqual(z["line"],1.)
                self.assertAlmostEqual(z["interval"],1.)
                self.assertAlmostEqual(z["radar"],.75*c.LENGTH/(2*np.pi))
        self.assertAlmostEqual(record["curvature"],0.)
        self.assertAlmostEqual(record["relative"],0.)
        # A local rescaling that speeds up the second clock cannot pass this test.
        phase[1] += .0001*t*t
        self.assertGreater(abs(c.receiver(t,phase,c.LENGTH)["relative"]),.01)
