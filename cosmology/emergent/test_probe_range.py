"""Short-domain overlap, long-domain conditioning and an exact even Neumann mode."""
import unittest
from . import probe_range as r
import numpy as np


class Range(unittest.TestCase):
    def test_operator(self):
        for L in (96,1536):
            grid = r.integrated(1.,208,L)
            k = 2*np.pi/L
            y = np.cos(k*grid.x)
            rhs = -(k*k+grid.mu**2)*y
            self.assertLess(float(max(abs(grid.G@rhs-y))),2.e-10)
            self.assertLess(float(max(abs(grid.DG@rhs+k*np.sin(k*grid.x)))),2.e-10)

    def test_overlap(self):
        x = r.b.uniform("XC",.15,384,176,2)
        y = r.b.uniform("XC",.15,384,176,2,r.integrated)
        self.assertAlmostEqual(x["E"],y["E"],delta=2.e-10)
        self.assertAlmostEqual(x["S"],y["S"],delta=2.e-10)

    def test_long(self):
        z = r.b.uniform("XC",.15,1536,208,2,r.integrated)
        self.assertLess(abs(z["ratio"]),1.e-10)
        self.assertLess(abs(z["derivative_error"]),1.e-7)
