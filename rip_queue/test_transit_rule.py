"""Finite delay must come from the launch width and preserve the exit flux."""

import unittest
import numpy as np
from . import transit_rule as tr


class Rule(unittest.TestCase):
    def test_wait(self):
        y = np.array([0.0, 0.1, 1.0, 2.0])
        for h in (1, 2, 4):
            q, phi = tr.wait(y, h)
            np.testing.assert_allclose(
                q * np.exp(1j * phi), (1 - 1j * y / h) ** (-h), atol=2e-15
            )
            self.assertTrue(np.all(q <= 1))
            self.assertTrue(np.all(q >= 0))

    def test_bin(self):
        levels = np.array(
            [
                [0, 0, -0.5],
                [1, 0, -0.1],
                [1, 1, 0.1],
                [1, 2, 0.3],
                [1, 3, 0.6],
                [0, 1, 0.2],
                [0, 2, 0.4],
            ]
        )
        result = tr.binwidth(levels)
        np.testing.assert_allclose(result, [0.0, 0.0, 0.2, 0.25, 0.3, 0.3, 0.2])
        self.assertAlmostEqual(result[2], tr.binwidth(levels[::-1])[-3])

    def test_flux(self):
        for y in (1e-8, 0.001, 0.1, 1.0, 10.0):
            a = np.array([0.00002, 0.13, 0.02])
            phi = np.array([0.01, 0.07, 1.3])
            b = np.array([0.6, 0.8j, 0.0])
            u = np.array([0.6, -0.8, 0.0])
            q, z = tr.wait(y * np.array([0.0, 0.1, 1.0]), 1)
            v, r = tr.solve(b, a, phi + z, u, q)
            self.assertAlmostEqual(sum(abs(v + b) ** 2 + r), 1.0, places=11)
            self.assertGreater(sum(r), -1e-14)
            d, e = tr.solve(b, a, phi, u, np.ones_like(a))
            np.testing.assert_allclose(d, tr.rp.return_delta(b, a, phi, u))
            self.assertEqual(sum(e), 0.0)

    def test_batch(self):
        p = np.array([0.1, 1.0])[None]
        eps = np.array([-0.125, 0.25])[None]
        q, z = tr.factors(
            p, eps, np.array([[0, 0.05]]), np.array([[2.0], [3.0]]), 0.5, tr.RULES
        )
        self.assertEqual(q.shape, (len(tr.RULES), 2, 2))
        self.assertEqual(q.shape, z.shape)
        for k in ("free-delay", "free-spread", "escape", "cell"):
            np.testing.assert_array_equal(q[tr.RULES.index(k), :, 0], 1.0)
