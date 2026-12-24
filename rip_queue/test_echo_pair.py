"""Cross-check separately driven singlet and triplet excitations."""

import unittest

import numpy as np

from . import echo_pair as ep
from . import echo_search as search
from . import echo_store as es


class Pair(unittest.TestCase):
    def test_linear_spin_separation(self):
        if not es.sw.LOCAL.is_dir():
            self.skipTest("Stored packet data needed")
        model = search.Detector(es.sw.LOCAL, None, 34, 54.4)
        prof = model.profile(es.SHAPES[49])
        a = np.exp(1j * np.linspace(-1, 1, 20)).reshape(1, -1, 2)
        b = np.ones_like(a)
        c = ep.columns(prof, a)
        u = ep.columns(prof, np.where(np.array([1, 0]), a, b))
        v = ep.columns(prof, np.where(np.array([0, 1]), a, b))
        np.testing.assert_allclose(c, u + v - ep.columns(prof, b), atol=2e-12, rtol=0.0)
        rows = model.beam
        self.assertEqual(len(ep.CUTS), c.shape[-1])
        self.assertTrue(all(rows.mask[i] for i in ep.CUTS))

    def test_pairs_at_boundary(self):
        a = np.array([[[1.0, 0.0], [0.0, 0.5]], [[2.0, 2.0], [1.0, 0.0]]])
        x = ep.intersection(a, np.array([1.0, 0.0]), np.array([2.0, 1.0]))
        self.assertEqual(set(map(tuple, x)), {(0, 0), (0, 1)})

    def test_pruning_matches_all_pairs(self):
        rows = [{"priority": True, "lower": 0.4, "upper": 0.8} for _ in range(106)]
        rng = np.random.default_rng(42)
        a = np.full((50, 2, len(ep.eb.ROWS), 2), 0.5)
        a[:, :, :, 0] = 0.3
        a[:, :, 0:3, 0] = rng.random((50, 2, 3))
        a[:, :, -2:, 0] = rng.random((50, 2, 2))
        a[:, :, -2:, 1] = rng.uniform(0.3, 0.7, (50, 2, 2))
        x = a[:, None, 0] + a[None, :, 1]
        y = x[..., 0] / x[..., 1]
        n = np.all((y >= 0.4) & (y <= 0.8), axis=-1).sum()
        self.assertGreater(n, 0)
        self.assertEqual(ep.solve(a, rows)["matches"], n)
        a[:, :, -1, 0] = 0
        self.assertEqual(ep.solve(a, rows)["matches"], 0)
