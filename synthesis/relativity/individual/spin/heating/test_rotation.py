"""Independent moment, injection and archive checks for the rotation test."""

import unittest
import numpy as np
from . import rotation as r


class Rotation(unittest.TestCase):
    def test_uniform_disk(self):
        for n in r.GRID["order"]:
            x, w = r.disk(n)
            self.assertTrue(np.all(w > 0))
            for power, moment in enumerate((1, 0, 0.25, 0, 0.125)):
                self.assertAlmostEqual(float(w @ (x**power)), moment, places=13)

    def test_signed_contrast(self):
        fast = np.array([3., 1., 0.])
        slow = np.array([3., 0., 0.])
        for real, expected in ((fast, 1.), (slow, -1.)):
            c = r.contrast(fast, slow, real)
            self.assertAlmostEqual(c["delta_chi2"], expected)
            self.assertAlmostEqual(c["distance"], 1.)
            self.assertAlmostEqual(c["inject_fast"], expected + 2.)
            self.assertAlmostEqual(c["inject_slow"], expected)
        # The archive forms chi2(second) - chi2(first), in that order.
        original = r.contrast(fast, slow, fast)["delta_chi2"]
        self.assertAlmostEqual(original, np.sum((fast-slow)**2))
        self.assertAlmostEqual(r.contrast(slow, slow, fast)["distance"], 0.)

    def test_derivative_norm(self):
        for width in (0.25, 1., 2.):
            x = np.arange(-12., 12., 0.001) * width
            g = np.exp(-0.5 * (x / width)**2) / (np.sqrt(2*np.pi)*width)
            numerical = np.linalg.norm(g * x / width**2) * np.sqrt(0.001 * width)
            self.assertAlmostEqual(r.derivative(width), numerical, places=11)

    def test_inputs(self):
        self.assertEqual(len(r.ARCHIVE["runs"]), len(r.SETTINGS))
        self.assertEqual(r.FRACTION, 0.037)
        self.assertLess(r.LIMIT, 0.0578)
        self.assertGreater(r.LIMIT, 0.0577)
        for aperture in r.GRID["aperture"]:
            k, speed = r.orbit(aperture)
            self.assertTrue(333 < k < 336)
            self.assertTrue(70 < speed < r.MAX_ROTATION)
            if aperture == 5:
                self.assertAlmostEqual(k, 334.120, places=3)
