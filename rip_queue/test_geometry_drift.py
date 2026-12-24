"""Reconstruct the angles lost at the nearby energy using their actual counts."""

import unittest
from . import geometry_drift as g


class Drift(unittest.TestCase):
    def test_loss(self):
        z = g.angles()
        self.assertEqual([z[i] for i in [62, 63, 67, 68]], [60, 70, 120, 140])
        self.assertEqual(len(z), 4)
