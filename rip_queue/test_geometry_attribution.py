"""Observe the effects of individual paths on the pooled backward ratio."""

import unittest
import numpy as np
from . import geometry_attribution as ga


class Attribution(unittest.TestCase):
    def test_exact(self):
        old = np.array([[1.0, 2.0], [3.0, 1.0]])
        new = np.array([[4.0, 1.0], [2.0, 4.0]])
        weights = np.array([0.25, 0.75])
        y, w = ga.split(old, new, weights)
        self.assertAlmostEqual(w.sum(), y[1] - y[0])
        self.assertAlmostEqual(y[1], (weights @ new)[0] / (weights @ new)[1])
        self.assertAlmostEqual(y[0], (weights @ old)[0] / (weights @ old)[1])
        np.testing.assert_allclose(ga.split(new, old, weights)[1], -w)
