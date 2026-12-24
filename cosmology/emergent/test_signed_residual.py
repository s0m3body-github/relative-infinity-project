"""Residuals are differences of histories. Carry the zero-step checks too."""
import unittest
from . import signed_residual as r
from .test_zero_mean import ZeroMean


class Residual(unittest.TestCase):
    def test_orders(self):
        for p in (2,3,6):
            v = r.np.array([1.,-1.,2.])
            z = {s:v/s**p-v/s**4 for s in (1,2,4)}
            a = r.residual(z)
            self.assertAlmostEqual(a["1"]["factor"],2**p)
            self.assertLess(a["1"]["errors"][str(2**p)],1.e-12)

    def test_opposite(self):
        z = {1:r.np.array([1.,-1.]),2:r.np.array([-1.,1.])/16}
        q = r.residual(z)
        self.assertAlmostEqual(q["1"]["rms"],2.)

    def test_symmetry(self):
        v = r.reflect("AC",24,True,4)
        self.assertGreater(v["unexchanged"],1.e-8)
        self.assertLess(v["exchanged"],1.e-9)
