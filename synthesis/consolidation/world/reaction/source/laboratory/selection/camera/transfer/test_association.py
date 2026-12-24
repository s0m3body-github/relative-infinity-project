"""Reversing a velocity preserves every even response."""
from math import exp
import unittest
import numpy as np
from . import association as a


class Reversal(unittest.TestCase):
    def test_even_and_odd(self):
        w = np.array([.15,.35,.35,.15])
        self.assertAlmostEqual(a.odd(w,np.array([.2,.9,.9,.2])),0.)
        x = np.array([.1,.4,.6,.9])
        self.assertAlmostEqual(a.odd(w,x),w@((x-.5)**2))

    def test_asymmetric_masses(self):
        w,x = np.array([.6,.1,.3]),np.array([.8,.1,.6])
        q = np.repeat(x,[6,1,3])
        self.assertAlmostEqual(a.odd(w,x),np.mean((q-q[::-1])**2)/4)

    def test_exact_emission_interval(self):
        z = .72
        lo,hi = a.window(28,z,z,(z*exp(-28/60),z*exp(-28/85)))
        self.assertAlmostEqual(lo,60.)
        self.assertAlmostEqual(hi,85.)
        self.assertIsNone(a.window(28,z,z,(.001,.002)))
        self.assertIsNone(a.window(28,z,z,(.74,.81)))
