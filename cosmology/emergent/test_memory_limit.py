"""Shape integral and time convention for the long pulse study."""
import unittest
import numpy as np
from . import memory_limit as l


class MemoryLimit(unittest.TestCase):
    def test_derivative_norm(self):
        for shape in l.p.SHAPES:
            first,second = l.norms(shape)
            self.assertAlmostEqual(first,l.p.J,places=10)
            f = l.p.drive(shape,4096)[:-1]
            d = (np.roll(f,1)-2*f+np.roll(f,-1))*4096**2
            self.assertAlmostEqual(float(np.mean(d*d))/second,1.,delta=5.e-5)

    def test_mean(self):
        y = np.arange(513.)
        r = l.read(y)
        self.assertEqual(r["cut"],0.)
        self.assertEqual(r["mean"],384.)
        self.assertEqual(r["span"],256.)

    def test_reference(self):
        self.assertFalse(l.prior()["flags"])
        self.assertEqual(l.prior()["trials"],132)
