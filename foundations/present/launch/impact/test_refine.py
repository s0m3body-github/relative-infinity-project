import unittest
from math import sqrt
import numpy as np
from .refine import impacts, contour, signed_fit, panels, motion
from simulator.present.field import profile


class Independent(unittest.TestCase):
    def test_exact_flash(self):
        n = 32
        t = np.arange(32*n+1)/n
        x = np.arange(-12*n,12*n+1)/n
        for v in (-.185,0.,.185):
            fields = profile(x,t[:,None],v,1.,.4)
            centres, angles = contour(fields,n)
            shots = impacts(centres,angles,n)
            self.assertEqual(len(shots),21)
            self.assertLess(max(abs(r[-1]) for r in shots),1e-6)
            self.assertAlmostEqual(motion(centres,angles,n)[0],v,places=7)

    def test_emitted_tags(self):
        n = 32
        x = np.arange(-24*n,24*n+1)/n
        t = np.arange(-1,32*n+1)/n
        f = profile(x,t[:,None],-.0002,1.,.4)
        fits = panels(f,n,32*n)
        self.assertAlmostEqual(fits[0]["v"],-.0002,delta=2e-6)
        self.assertAlmostEqual(fits[2]["omega"],sqrt(.84),delta=1e-5)
        self.assertIsNone(signed_fit([],0,32))

    def test_ambiguity(self):
        with self.assertRaises(ValueError):
            contour(np.zeros((12,64),complex),8)
