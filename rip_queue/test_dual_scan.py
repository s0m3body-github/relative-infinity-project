"""Cross-check a reciprocal two-line angular calculation against direct readout."""

import unittest

import numpy as np

from . import dual_scan as ds


class Scan(unittest.TestCase):
    def setUp(self):
        if not ds.sw.LOCAL.is_dir():
            self.skipTest("Needs stored packets")

    def test_counts(self):
        for e in (100, 54.4, 50, 54):
            d = ds.et.search.Detector(ds.sw.LOCAL, None, 34, e)
            p = ds.Profile(d, ds.dl.PAIRS[277])
            ids = np.array([0, 31, 53, 112, 222])
            rate = np.array([0.0, 0.03, 0.22, 1.0, 2.0])
            delta, var = p.change(ids, rate)
            y = p.counts(delta, var)
            for i in range(len(ids)):
                z = p.expand(delta[i])
                expected = ds.sw.ar.laws.Detector(34, e, d.packets).predict(z)
                np.testing.assert_allclose(
                    y[i, :, 0] / y[i, :, 1], expected[: len(y[i])], atol=2e-10, rtol=0.0
                )
                for j, w in d.packets.items():
                    np.testing.assert_allclose(
                        (abs(w["start"] + z[j]) ** 2).sum(axis=-1),
                        1.0,
                        atol=2e-10,
                        rtol=0.0,
                    )
            dec = p.change(ids, rate, "off")[0]
            z = p.z[ids]
            r = p.prompt(ids, rate)
            for i in range(2):
                single = ds.dl.es.factor(
                    p.disconnected[ids, i, i, None, None], r[..., i]
                )
                np.testing.assert_allclose(
                    dec[..., i], (single - 1) * p.x[..., i], atol=2e-10
                )
            self.assertEqual(z.shape, (len(ids), 2, 2))

    def test_erased_quadrature(self):
        from scipy.linalg import hadamard

        p = ds.Profile(
            ds.et.search.Detector(ds.sw.LOCAL, None, 34, 54.4), ds.dl.PAIRS[276]
        )
        change, var = p.change(np.array([117]), np.array([0.22]), "erase")
        signs = hadamard(64)[:, 1:41].reshape(64, 10, 2, 2)
        mean = p.counts(change + signs * np.sqrt(var)).mean(axis=0)
        np.testing.assert_allclose(mean, p.counts(change, var)[0], atol=2e-10, rtol=0.0)

    def test_zero_and_training(self):
        p = ds.Profile(
            ds.et.search.Detector(ds.sw.LOCAL, None, 34, 100), ds.dl.PAIRS[27]
        )
        rows = ds.rows()["100"]
        a = ds.fit(p, rows)
        self.assertEqual(len(a[0]), len(ds.LAWS))
        self.assertLessEqual(max(a[0]), 0.722038)
        with self.assertRaises(ValueError):
            ds.fit(p, ds.rows()["54.4"])
