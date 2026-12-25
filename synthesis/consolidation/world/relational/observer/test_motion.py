"""Check sign convention, the free orbit and threshold with the original interaction."""
from math import pi
import unittest
import numpy as np
from simulator import observer_register as law
from . import motion


class Motion(unittest.TestCase):
    def test_quadrature_force(self):
        z = np.array([[1.,0.,0.,0.],[1j,0.,0.,0.]],complex)
        x = np.array([-.25,.25])
        p = np.array([1.,-1.])
        self.assertAlmostEqual(law.generator(4,1,0,z),pi)
        law.interact(4,1,0,x,p,z,.2)
        self.assertGreater(p[1],-1.)
        self.assertAlmostEqual(sum(p),0.)
        np.testing.assert_allclose(np.sum(abs(z)**2,axis=1),[1.,1.],atol=1.e-14)

    def test_flight(self):
        self.assertAlmostEqual(motion.flight(0.)["duration"],1.)
        self.assertAlmostEqual(motion.flight(0.)["x"],-7.5)
        self.assertLess(motion.flight(-pi)["x"],-7.5)
        self.assertGreater(motion.flight(pi)["x"],0.)
        with self.assertRaises(ValueError):
            motion.flight(1.)

    def test_whole_intervals(self):
        self.assertEqual(len(motion.support()),18)
        for u in motion.support():
            self.assertLess(u["max_duration"],8.)
            self.assertLess(u["position"][0],u["position"][1]+1.e-14)
