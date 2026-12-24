"""Recompute the finite phases in the dense feedback equation."""

import unittest
import numpy as np
from . import coherence_dense as d


class Dense(unittest.TestCase):
    def test_limit(self):
        k = np.array([0.15, 0.12, 0.02])
        e = np.array([-0.125, 0.12, 0.6])
        L = 3.0
        y = d.travel(k, e, L, 0.0, None)
        np.testing.assert_allclose(y, np.exp(1j * L * d.cr.momentum(k)))
        a = d.travel(k, e, L, 0.03, -1.0)
        b = d.travel(k, e, L, 0.03, 1.0)
        z = d.travel(k, e, L, 0.03, None)
        np.testing.assert_allclose(z, (a + b) / 2)
        self.assertAlmostEqual(abs(z[0]), 1.0)
        self.assertLess(abs(z[1]), 1.0)
        self.assertAlmostEqual(abs(a[2]), 1.0)
        self.assertEqual(b[2], 1.0)

    def test_expansion(self):
        for index, n in [(0, 1), (6, 2), (7, 1)]:
            v = d.events(index, "pair")
            self.assertEqual(len(v), n)
            self.assertAlmostEqual(sum(q for z, q in v), 1.0)
