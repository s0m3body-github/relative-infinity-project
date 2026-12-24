"""Interference and the integrated denominator must be apportioned without double counting."""

import unittest
import numpy as np
from . import coherence_forward as f


class Forward(unittest.TestCase):
    def test_components(self):
        z = np.array([[1 + 1j, 0.5j], [0.2, 0.1j], [-0.1j, 0.15]])
        w = np.array([0.3, 0.7])
        y = z + np.array([[0.1, 0.4j], [0.2, -0.25j], [0.3, 0.2j]])
        terms = f.interference(z, y, w)
        value = lambda v: abs(v.sum(axis=0)) ** 2 @ w
        self.assertAlmostEqual(sum(terms), value(y) - value(z))
        np.testing.assert_allclose(terms, -f.interference(y, z, w))
        np.testing.assert_allclose(f.interference(z, z, w), 0.0)

    def test_ratio(self):
        v = np.array([[0.03, 0.1], [-0.1, 0.02], [0.0, -0.03]])
        a = np.array([0.44, 1.3])
        b = a + v.sum(axis=0)
        terms = f.ratio_terms(a, b, v)
        self.assertAlmostEqual(sum(terms), b[0] / b[1] - a[0] / a[1])
        np.testing.assert_allclose(terms, -f.ratio_terms(b, a, -v))
        with self.assertRaises(ValueError):
            f.ratio_terms(a, b, 2 * v)
