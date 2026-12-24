"""Preserve training-only selection, common weights, signed measurements and free diagnostics."""

import unittest

import numpy as np

from . import dual_trials as dt


class Trials(unittest.TestCase):
    def test_scoring(self):
        rows = dt.ds.rows()
        y = np.array([r["reference"] for r in rows["54.4"]])[None]
        z = dt.metrics(rows, 54.4, y)
        self.assertEqual(z[0, 9], 64)
        self.assertEqual(z[0, 12], 8)
        self.assertTrue(dt.hits(z)[0])
        y[0, 99] = 0.01
        self.assertEqual(dt.metrics(rows, 54.4, y)[0, 12], 7)
        y[0, 68] = 1.91
        self.assertFalse(dt.hits(dt.metrics(rows, 54.4, y))[0])

    def test_survey(self):
        if not dt.ds.sw.LOCAL.is_dir():
            self.skipTest("Needs stored packets")
        model = dt.Survey(dt.ds.sw.LOCAL, None)
        a, b, v, err = model.calibrate(27)
        self.assertEqual(v.shape, (3, len(dt.ds.IDS), 2, 17))
        np.testing.assert_allclose(
            v[0, dt.ds.MIX == 0], v[1, dt.ds.MIX == 0], rtol=0.0, atol=1e-10
        )
        self.assertLess(err, 1e-9)
        self.assertLessEqual(max(a), 0.722038)
        for t in (0, 1, 2):
            np.testing.assert_allclose(v[t, b == 0], v[0, b == 0], atol=1e-10)
        grid = model.free(27, np.array([0.0, 0.05]))
        self.assertEqual(grid["count"], len(dt.ds.IDS) * 2)
