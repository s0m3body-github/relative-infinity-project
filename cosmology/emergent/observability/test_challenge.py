"""Regression obligations for the four preregistered follow-ups."""
import math
import unittest
import numpy as np


class Bridge(unittest.TestCase):
    def test_prepared_port(self):
        from .bridge import coeff
        for j in range(32):
            a = coeff(j)
            np.testing.assert_allclose(coeff(-j),a.conj(),atol=2e-15)
            np.testing.assert_allclose(coeff(j+16),a[::-1],atol=2e-15)
            self.assertAlmostEqual(a.sum(),1)
            self.assertAlmostEqual(abs(coeff(j+8)[1])**2,.5+a[1].imag)
            self.assertAlmostEqual(a[0]-a[1],np.exp(-1j*math.pi*j/16))

    def test_observer_must_not_see_the_clock(self):
        from .bridge import panel
        trace = np.zeros((4,49,4))
        trace[:,:,-1] = np.arange(4)[:,None]
        trace[1,:,0] = 2.e-6
        out = panel(trace,np.zeros((4,3)),4,(0,2))
        self.assertEqual(out["overlap"],6)
        self.assertEqual(out["clock_conflicts"],6)
        self.assertEqual(out["motion_conflicts"],0)
        self.assertIsNone(out["first"])

    def test_fair_source(self):
        from .aperture import bump
        x = np.arange(-3*128,0)/128
        energies = [np.sum(bump(x,d,1.)**2)/256 for d in (4,8,12)]
        np.testing.assert_allclose(energies,energies[1],atol=1e-14)
        self.assertAlmostEqual(bump(np.array([-1.5]),8,.5)[0],.5)


class Recovery(unittest.TestCase):
    def test_equal_fringes(self):
        from .recovery import integrate
        a,b = [np.array(integrate(e, .5,16)) for e in (-1,1)]
        np.testing.assert_allclose(a[:6],b[:6],atol=1e-11,rtol=0.)
        self.assertTrue(np.all(b[6:8]-a[6:8]>2e-4))
        self.assertAlmostEqual(a[1]-a[0],9/32,places=11)


class Fibre(unittest.TestCase):
    def test_controls(self):
        from .fibre import point, read, analytic
        self.assertAlmostEqual(point(.6,.6,math.pi/3,10,1,0),.5)
        for t in (math.pi/3,-math.pi/3):
            y = read(.3,.9,t,10,1,0.,15.,0.,.5,64)
            self.assertAlmostEqual(y,analytic(.3,.9,t,10,1,15,0,.5),places=11)
            self.assertAlmostEqual(read(.3,.9,t,0,1,1.,15,0.,1.,32),
                                   point(.3,.9,t,0,1,0),places=11)
