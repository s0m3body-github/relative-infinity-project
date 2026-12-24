"""Measure the short return's effect in the complete fresh detector."""

import unittest
import numpy as np
from . import geometry_crossing as gc


class Crossing(unittest.TestCase):
    def test_isolated_exit(self):
        for a in (0.05, 0.00001):
            for phi in [3 * np.pi, 3 * np.pi + np.arctan(a), 2.0]:
                r = (1 - a) / (1 + a)
                z = np.exp(2j * phi)
                delta = (r - 1) - (1 - r * r) * z / (1 - r * z)
                self.assertAlmostEqual(
                    gc.power(np.array([2j]), np.array([2j * delta])),
                    gc.gl.intensity(a, phi),
                    places=9,
                )

    def test_resolved(self):
        self.assertEqual(gc.gl.rp.LAWS[96], (1, 0, 0, 0, 0, 0))
        self.assertEqual(203 * 192 + 96, 39072)
        self.assertEqual(gc.gl.rp.SHAPES[203].radius * (1 - 1 / 256), gc.gl.SHORT)
