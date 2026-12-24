"""Small changes of an energy boundary can move a narrow return."""

import unittest
import numpy as np
from . import coherence_edge as e


class Edge(unittest.TestCase):
    def test_exact_zero(self):
        k = np.array([0.031, 0.1, 0.4, 0.233])
        eps = np.array([0.102, 0.1, 0.31, -0.125])
        values = e.phases(k, eps, 0.3, 13.2, np.array([1.0, 0.999, 0.0]))
        self.assertEqual(values.shape, (3, 2, 4))
        np.testing.assert_array_equal(values[0, 1, :2], 0.0)
        np.testing.assert_allclose(values[2, 0], values[2, 1])
        np.testing.assert_allclose(values[..., 3], 13.2 * e.cr.momentum(k[3]))
        self.assertGreater(values[1, 1, 0], 0.0)
        with self.assertRaises(ValueError):
            e.phases(k, eps, 0.3, 13.2, np.array([1.01]))

    def test_sensitive_limit(self):
        k = np.array([0.03])
        z = e.phases(k, 2 * k, 0.2, 22.0, np.array([1.0, 1.0 - 1e-12]))[:, 1]
        delta = e.rp.return_delta(np.ones(1), np.array([1e-9]), z, np.zeros(1))
        self.assertAlmostEqual(delta[0, 0], -2.0)
        self.assertLess(abs(delta[1, 0]), 0.001)
