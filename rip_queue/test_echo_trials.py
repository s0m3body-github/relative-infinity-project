"""One fixed preparation across all energies, with matching phase controls."""

import unittest

import numpy as np

from . import echo_trials as et


class Fits(unittest.TestCase):
    def test_scales_and_off(self):
        a = np.array([[0.1, 1.0], [2.0, 0.0]])
        s = et.es.SHAPES[19]
        for j in range(3):
            loop = np.array([0, 5, 12, 16, 31])
            spin = np.full(len(loop), j)
            strength = np.array([0.0, 0.1, 0.5, 1.0, 2.0])
            f, r = et.factors(s, a, 54.4, loop, spin, strength)
            np.testing.assert_array_equal(f[0], np.ones_like(a))
            np.testing.assert_allclose(abs(f), 1, atol=2e-13, rtol=0.0)
            np.testing.assert_array_equal(
                r, et.factors(s, a, 100, loop, spin, strength)[1]
            )
            if j:
                np.testing.assert_array_equal(r[:, :, 2 - j], np.ones((len(loop), 2)))

    def test_no_test_energy_input(self):
        if not et.es.sw.LOCAL.is_dir():
            self.skipTest("Stored packet data needed")
        model = et.Survey(et.es.sw.LOCAL, None)
        s = et.es.SHAPES[12]
        p = model.beams[(34, 100)].profile(s)
        a, b = et.fit(p, model.rows["100"])
        self.assertEqual(len(a), 96)
        self.assertEqual(len(b), 96)
        err = et.signed(
            model.rows["100"][:25], p.counts(np.ones((1, *p.activity.shape)))[:, :, 0]
        )
        self.assertAlmostEqual(
            float(np.mean((2 * err) ** 2)) ** 0.5, 0.72203796, places=6
        )
        self.assertLessEqual(max(a), 0.722038)
        trial = model.run(12)
        self.assertEqual(trial["trained"].shape, (2, 96, 2, et.COLUMNS))
        self.assertTrue(np.all(np.isfinite(trial["trained"])))
        self.assertEqual(trial["grid"]["count"], 96 * len(et.GRID))
