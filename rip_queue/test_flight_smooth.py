"""Smooth interpolation of the flight distances keeps the original variance."""

import unittest
import numpy as np
from . import flight_smooth as ss


class Smooth(unittest.TestCase):
    def test_uniform(self):
        for k in (8, 16, 32):
            x, w = ss.uniform(k)
            self.assertTrue(np.all(w > 0))
            self.assertAlmostEqual(w.sum(), 1.0)
            self.assertAlmostEqual(w @ x, 0.0)
            self.assertAlmostEqual(w @ (x * x), 0.5)
            self.assertAlmostEqual(w @ (x**4), 0.45)

    def test_convex(self):
        x, w = ss.uniform(32)
        a = np.arange(11.0)
        data = np.stack([a * t * t for t in x])
        self.assertTrue(np.allclose(ss.average(data, w), a / 2))
