import unittest
import numpy as np
from . import radio as r


class Radio(unittest.TestCase):
    def test_records(self):
        self.assertEqual(len(r.INDEX), 8)
        self.assertEqual(sum(len(r.archive(key).P) for key in r.INDEX), 114758)
        y = r.archive(r.TRAIN)
        self.assertTrue(np.all(y.sigma > 0))
        self.assertTrue(np.allclose(y.P, np.abs(y.z) ** 2 - 2 * y.sigma**2))
        self.assertAlmostEqual(r.screen(y, 0).min(), 1.0)
        self.assertTrue(np.all(r.screen(y, 1) <= 1))

    def test_rays(self):
        for law in ("gr", "exp", "reciprocal", "flat", "quadratic"):
            b, weights = r.brightness(law, 56)
            self.assertTrue(np.all(weights >= 0))
            self.assertLess(abs(weights.sum(axis=1) - 1).max(), 1e-12)
            v0, v1 = r.transform(b, weights, np.array([0.0, 0.05, 1.0, 2.0]))
            self.assertLess(abs(v0[:, 0] - 1).max(), 1e-12)
            self.assertTrue(np.all(v1[:, 0] == 0))

    def test_enrichment(self):
        z = []
        for n in (112, 224):
            b, w = r.brightness("exp", n)
            z.append(np.array(r.transform(b, w, np.linspace(0, 1.8, 100))))
        self.assertLess(np.max(np.abs(z[1] - z[0])), 0.0005)

    def test_station_phase_invariance(self):
        y = r.archive("097-lo-hops")
        phase = {s: x for x, s in enumerate(sorted(set(y.t1) | set(y.t2)))}
        shift = np.array([phase[a] - phase[b] for a, b in zip(y.t1, y.t2)])
        i, j, k = r.triples(y)
        self.assertGreater(len(i), 250)
        x = y.z * np.exp(1j * shift)
        np.testing.assert_allclose(
            x[i] * x[j] * x[k].conj(), y.z[i] * y.z[j] * y.z[k].conj(), atol=2e-14
        )
