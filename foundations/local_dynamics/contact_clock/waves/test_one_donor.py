"""One complex incident record per band, two geographically distinct forecasts."""

import unittest
import numpy as np
from . import one_donor as j


class Transfer(unittest.TestCase):
    def test_alignment_and_single_donor(self):
        data = j.samples()
        self.assertEqual(data.shape, (69, 3, 3))
        for sign in (-1, 1):
            w = j.ratios(0.35, 86, sign)
            alt = j.ratios(0.35, 86, sign, reference=True)
            np.testing.assert_allclose(w, alt, atol=2e-7, rtol=0.0)
            before = j.forecast(data, w)
            data[0, [0, 2]] += 99
            np.testing.assert_array_equal(j.forecast(data, w), before)
            # If the donor changes, both target predictions must move.
            data[0, 1] += 5
            self.assertTrue(np.all(abs(j.forecast(data, w) - before) > 0))

    def test_noise_and_null(self):
        data = j.samples()
        w = j.ratios(0.35, 86, 1)
        out = j.score(data, w)
        self.assertEqual(len(out["joint"]["residual"]), 12)
        self.assertEqual(np.shape(out["joint"]["covariance"]), (12, 12))
        self.assertGreater(abs(out["joint"]["covariance"][0][3]), 1.0e-6)
        self.assertAlmostEqual(
            j.score(data, np.zeros(2))["H"]["distance"], 67.053, places=3
        )
        data[0] = data[1:].mean(axis=0)
        self.assertLess(j.score(data, w)["joint"]["distance"], 1e-14)
        with self.assertRaises(ValueError):
            j.combine([])
