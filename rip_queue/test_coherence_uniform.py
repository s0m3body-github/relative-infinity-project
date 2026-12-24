"""Reapply one signed exclusion to all quadratures as an aliasing check."""

import unittest
import numpy as np
from . import coherence_uniform as q


class Uniform(unittest.TestCase):
    def test_signed(self):
        x = np.array([[[1.0, 2.0], [3.0, 1.0]], [[4.0, 4.0], [1.0, 1.0]]])
        c = [
            (0.0, 36, 8, {"lower": 0.75, "upper": 1.25}),
            (16.5, 34, 2, {"lower": 0.0, "upper": 2.0}),
        ]
        edges = [(0.0, 36, 8, "lower", 0.25), (16.5, 34, 2, "upper", 0.5)]
        np.testing.assert_allclose(q.margin(x, c, edges), [-0.625, 0.75])
        with self.assertRaises(ValueError):
            q.margin(x, c, [(0.0, 36, 8, "lower", -1.0)])
