"""One conserved unresolved energy for an entire collision versus fresh leg records."""

import unittest
import numpy as np
from . import coherence_rule as cr


class Rule(unittest.TestCase):
    def test_bounds_and_energy(self):
        eps = np.array([-0.125, 0.01, 0.5, 0.5, 0.0])
        kin = np.array([0.4, 0.15, 0.4, 0.01, 0.0])
        x = cr.band(eps, kin, 0.02)
        np.testing.assert_allclose(x, [0, 0.01, 0.02, 0.01, 0])
        for z in (-1, -0.5, 0, 0.7, 1):
            v = cr.shift(kin, x, z)
            after = cr.momentum(kin) + v
            got = after**2 / (1 + np.sqrt(1 + (after / cr.C) ** 2))
            np.testing.assert_allclose(
                got + eps + z * x, kin + eps, atol=2e-15, rtol=0.0
            )
            self.assertTrue(np.all(after >= -1e-14))
        with self.assertRaises(ValueError):
            cr.shift(kin, x, 1.1)

    def test_nodes(self):
        for mode in (2, 4, 8, 16, 32):
            x, w = cr.nodes(mode)
            self.assertAlmostEqual(sum(w), 1)
            self.assertAlmostEqual(w @ x, 0.0)
            self.assertAlmostEqual(w @ (x * x), 1 / 3)
        x, w = cr.nodes("pair")
        np.testing.assert_allclose(x, [-1.0, 1.0])
        np.testing.assert_allclose(w, [0.5, 0.5])

    def test_leg(self):
        a = np.array([0.01, 0.3])
        b = np.array([0.8, 0.6j])
        u = np.array([0.6, 0.8])
        phi = np.array([0.99, 1.17])
        offsets = np.array([[0.2, 0.3], [-0.2, -0.3]])
        q, z = cr.fresh(offsets, np.array([0.5, 0.5]))
        np.testing.assert_allclose(q, np.cos([0.2, 0.3]))
        delta, rel = cr.tr.solve(b, a, phi + z, u, q)
        frozen = np.array([cr.tr.rp.return_delta(b, a, phi + s, u) for s in offsets])
        self.assertAlmostEqual(sum(abs(b + delta) ** 2 + rel), 1.0)
        np.testing.assert_allclose((abs(frozen + b) ** 2).sum(axis=1), 1.0)
        self.assertGreater(
            max(abs((abs(frozen + b) ** 2).mean(axis=0) - (abs(b + delta) ** 2 + rel))),
            0.0001,
        )
        self.assertGreater(
            (abs(frozen + b) ** 2).mean(axis=0).sum(),
            (abs(frozen.mean(axis=0) + b) ** 2).sum(),
        )
