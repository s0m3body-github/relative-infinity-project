"""Cross-check continuum averaging against an explicit integral and dense scattering."""

import unittest
import numpy as np
from . import transit_predict as p


class Predict(unittest.TestCase):
    def test_return(self):
        energy = np.array([-0.5, -0.125, 0.12, 0.25, 0.5])
        speed = np.linspace(0.7, 1.3, 5)
        widths = np.array([0.0, 0.0, 0.185, 0.19, 0.25])
        for k in ("cell", "half-cell"):
            x = p.transfer(k, energy, widths, speed, 5.0, 0.3)
            for i, v in enumerate(x):
                size = widths[i] * (0.5 if k == "half-cell" else 1.0)
                nodes, w = np.polynomial.legendre.leggauss(24)
                expected = np.exp(1j * nodes * size * 2.5 / speed[i]) @ w / 2
                self.assertAlmostEqual(v, expected.real, places=14)
        for k in p.KEYS:
            v = p.transfer(k, energy, widths, speed, 5.0, 0.3)
            self.assertTrue(np.all(abs(v) <= 1))
            np.testing.assert_array_equal(v[:2], 1.0)
        with self.assertRaises(ValueError):
            p.transfer("unknown", energy, widths, speed, 5.0, 0.3)

    def test_width(self):
        z = np.array(
            [[1, 0, -0.125], [1, 1, 0.25], [0, 2, 0.2], [1, 2, 0.12], [1, 3, 0.5]]
        )
        np.testing.assert_allclose(p.cells(z), [0.0, 0.19, 0.4, 0.185, 0.25])
