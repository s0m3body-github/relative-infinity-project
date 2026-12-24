import unittest
import numpy as np
from . import overlap as o


class Exposure(unittest.TestCase):
    def test_isolation(self):
        names = [
            "GBT_LBAND_VEGAS",
            "GBT_LBAND_GUPPI",
            "GBT_SBAND_VEGAS",
            "PARKES",
            "GBT_LBAND_VEGAS",
            "GBT_LBAND_GUPPI",
        ]
        a = dict(
            mjd=np.array([0.03, 0.01, 0, 0, 400, 405]) / 86400, group=np.array(names)
        )
        i, j = o.pairs(a, 1)
        self.assertEqual(len(i), 1)
        self.assertEqual((list(i[0]), list(j[0])), ([1], [0]))
        i, j = o.pairs(a, 3600)
        self.assertEqual(len(i), 1)
        self.assertEqual(set(i[0]), {1, 5})
        self.assertEqual(set(j[0]), {0, 4})

    def test_no_common_delay(self):
        y = np.array([2.0, -3, 1, 7, 9, 10])
        bins = np.array([0, 0, 0, 1, 1, 1])
        w = np.arange(1.0, 7)
        X = np.array([y, y**2]).T
        a = o.contrast(X, w, bins)
        np.testing.assert_allclose(o.contrast(X + bins[:, None] * 11 - 5, w, bins), a)
        np.testing.assert_allclose(a.T @ (1 / w), 0, atol=1e-12)

    def test_paired_score(self):
        from . import paired, refit as f, chromatic

        p = f.grid(2, 5)
        I = lambda m: m * 0 + 1.425
        pairs = chromatic.compare(p, "alternate", I, 13.85, 5, o.load)
        self.assertGreater(max(pairs["historical"]["prior"]), 22.36)
        for k in ("guppi1", "vegas1", "half1", "half3600"):
            self.assertLess(max(pairs[k]["prior"]), 22.36)
        for k in ("guppi3600", "vegas3600"):
            self.assertGreater(max(pairs[k]["prior"]), 22.36)
        with self.assertRaises(ValueError):
            paired.reduce([])
