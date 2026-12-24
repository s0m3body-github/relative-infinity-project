"""Preserve detector numerators and denominators when testing an unseen energy."""

import unittest
import numpy as np
from . import geometry_probe as g


class Probe(unittest.TestCase):
    def test_mix(self):
        z = {1: np.array([[2.0, 1.0]]), 2: np.array([[1.0, 2.0]])}
        v = g.combine(z, [(1, 0.25), (2, 0.75)])
        self.assertAlmostEqual(v[0, 0] / v[0, 1], 5 / 7)
        with self.assertRaises(ValueError):
            g.combine(z, [(1, 0.95)])
