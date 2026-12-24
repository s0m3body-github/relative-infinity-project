"""Directed difference on unit-count readings only."""

import unittest
import numpy as np
from . import g_effect as g


class Effect(unittest.TestCase):
    def test_down(self):
        y = np.array([[0.4, 1.0], [0.1, 1.0]])
        x = y[::-1]
        z = g.difference(x, y)
        self.assertTrue((z[:, 0] < x[:, 0] - y[:, 0]).all())
        self.assertTrue((z[:, 1] == 1.0).all())
        with self.assertRaises(ValueError):
            g.difference(x, 2 * y)
