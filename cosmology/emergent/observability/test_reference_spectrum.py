"""Check mode normalization, cutoff units and unwrapped free drift."""
import numpy as np
import unittest
from . import reference_spectrum as s


class Spectrum(unittest.TestCase):
    def test_one_mode(self):
        n = 64
        phi = 2*np.pi*25*np.arange(48*n)/n
        record = s.spectrum(phi,n)
        self.assertAlmostEqual(record["upper_third"],1.)
        self.assertAlmostEqual(record["above_32"],0.)
        self.assertAlmostEqual(record["above_16"],1.)
        self.assertAlmostEqual(record["total"],1.)

    def test_coast(self):
        t = 2*np.pi*np.arange(48*64)/(48*64)
        r = s.coast(64,256,np.sin(t),np.cos(t),24)
        self.assertLess(r["gradient_error"],1e-8)
        self.assertGreater(r["gradient_peak"],64*np.pi)
