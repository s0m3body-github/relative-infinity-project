import math
import unittest
import numpy as np
from . import robustness as r


class Checks(unittest.TestCase):
    def test_interior_minimum(self):
        y = math.sqrt(3)
        (pl, ph), (low, high) = r.bounds(1., 1., 1., 2., 1., 1.)
        self.assertAlmostEqual(low, 8/y**3)
        self.assertAlmostEqual(high, 2.)
        self.assertAlmostEqual(pl, .5)
        self.assertAlmostEqual(ph, .8)

    def test_window(self):
        n = 32
        x = np.arange(-32*n, 32*n)/n
        for k in (0., math.pi, 4*math.pi):
            val = r.weights(x, n) @ np.exp(1j*k*x)
            self.assertAlmostEqual(val.real, .5*np.sinc(k/(4*np.pi)), places=12)
            self.assertAlmostEqual(val.imag, 0., places=12)

    def test_rest(self):
        for case in ("base", "high", "low"):
            x, z, m, w = r.receiver.prepare(case, 7, 1, 64, 32)
            fields = z.reshape(len(x), 2, 2).transpose(2, 1, 0)
            k = 2*np.pi*np.fft.fftfreq(len(x), 1/64)
            dz = r.vector.rhs(fields, k, np.ones_like(x), 1/3)
            rates, _ = r.read(fields, dz, w, 64, r.weights(x, 64))
            np.testing.assert_allclose(rates, 1., rtol=0., atol=1e-8)
