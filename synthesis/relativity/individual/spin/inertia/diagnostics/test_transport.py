from fractions import Fraction as F
import cmath
import unittest
import numpy as np
from . import transport as t


class Transport(unittest.TestCase):
    def test_inertial_and_rotating_coordinates(self):
        for spin in (0.,.42,.95,1.,1.1):
            for delay in (.00001,1.,np.pi,11.8,193.7):
                for axes in (-.81,0.,.35,1.):
                    original=t.frames(1,spin,delay,axes,False)
                    mobile=t.frames(1,spin,delay,axes,True)
                    self.assertLess(abs(original-cmath.exp(-2j*delay)),2.e-12)
                    self.assertLess(abs(mobile-t.tensor(1,spin,delay)),2.e-12)
                    if spin==0:
                        self.assertAlmostEqual(original,mobile)
                    if spin==1:
                        self.assertAlmostEqual(mobile,1)
        self.assertAlmostEqual(t.frames(1,.5,np.pi,0,False),1)
        self.assertAlmostEqual(t.frames(1,.5,np.pi,0,True),-1)

    def test_intentional_wrong_sign_and_harmonic(self):
        exact=t.tensor(1,.88,.71)
        for wrong in (cmath.exp(-2j*(1+.88)*.71),cmath.exp(-2j*(1-2*.88)*.71),
                      cmath.exp(-1j*(1-.88)*.71)):
            self.assertGreater(abs(wrong-exact),.05)

    def test_regression_and_thermal_normalization(self):
        state=t.STATES[0]["state"]
        x,y,a,b,_=state
        q=t.h.a.quantities(state)
        self.assertAlmostEqual(t.direct(state,[1,1]),q["power"],places=10)
        self.assertAlmostEqual(t.direct(state,[0,0]),1,places=10)
        self.assertLess(t.direct(state,[.05,.05]),1)
        self.assertGreater(t.direct(state,[.05,.05]),q["power"])
        rate=t.I(9)
        c=t.cap(t.I(F(x)),16700,rate,F(1,5))
        old=t.c.e.cap(t.I(F(x)),16700,rate)
        self.assertTrue(c.overlaps(old))

    def test_geometry_grid(self):
        self.assertEqual(len(t.STATES),42)
        self.assertEqual(len({s["name"] for s in t.STATES}),42)
        self.assertEqual(sum(s["name"].startswith("gemini/") for s in t.STATES),20)
        self.assertEqual(len(t.h.r.EARLY),4)
