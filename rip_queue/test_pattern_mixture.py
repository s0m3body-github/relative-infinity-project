"""Mixtures are formed in measured counts. Each spin keeps its own weight budget."""

import unittest

import numpy as np

from . import pattern_mixture as pm
from . import pattern_sweep as sw


class Mixing(unittest.TestCase):
    def test_infeasible_and_interior(self):
        # Axes are sample, spin and lower-edge test. Passing requires both >=0.
        cube = np.array([[[1.0, -2.0], [1.0, -2.0]], [[-2.0, 1.0], [-2.0, 1.0]]])
        a = pm.optimize(cube)
        self.assertLess(a["value"], -0.99)
        self.assertLess(a["upper"], -0.99)
        ok = pm.optimize(cube + 1)
        self.assertGreater(ok["value"], 0.99)
        self.assertAlmostEqual(ok["upper"], ok["value"], places=7)

    def test_normalizations_and_spin_recombination(self):
        if not sw.LOCAL.is_dir():
            self.skipTest("Stored packet data needed")
        d = pm.Counts(sw.LOCAL, None, 34)
        for i in [0, 2, 41, 77, 160]:
            law = sw.LAWS[i]
            pairs = d.batch(law, [0.0, -0.25, 0.25])
            for t, p in zip([0.0, -0.25, 0.25], pairs, strict=True):
                z, _ = sw.changes(d.packets, sw.kernels(law, 54.4), [t])
                y = d.original.predict(z)
                total = p.sum(axis=0)
                np.testing.assert_allclose(
                    total[:, 0] / total[:, 1], y, atol=2e-10, rtol=0.0
                )
                v = pm.tests(p, d.rows).sum(axis=0)
                for k, r in enumerate(d.rows):
                    if r["priority"]:
                        self.assertEqual(
                            min(v[k]) >= 0, r["lower"] <= y[k] <= r["upper"]
                        )
