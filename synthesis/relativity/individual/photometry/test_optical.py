"""Controls for the paired optical decision. Run in the scheduled comparison."""

import unittest
from unittest.mock import patch
import numpy as np
from .common import DATA, paired, partition
from . import fits, compare


class OpticalTest(unittest.TestCase):
    def test_paired_cycles_and_sign(self):
        cycles = np.array([3, 3, 7, 9, 9])
        nights = np.array([0, 0, 1, 2, 2])
        r = paired(np.array([1.0, 2.0, 4.0, 5.0, -2.0]), cycles, nights)
        self.assertEqual(r["by_cycle"], {3: 3.0, 7: 4.0, 9: 3.0})
        self.assertEqual(r["quantiles"], [10.0, 10.0])
        self.assertEqual(compare.direction(r), 1)
        self.assertEqual(compare.direction(dict(r, quantiles=[-1.0, 10.0])), 0)
        self.assertEqual(compare.direction(dict(r, delete_night={"1": -2.0})), 0)

    def test_predictions_do_not_use_the_held_flux(self):
        from gravity.compact_binary.j0651.secondary.quadrature import geometry as g

        base = g.Photometry(DATA)
        with patch.object(
            g.orbit, "forecast", side_effect=AssertionError("decay leakage")
        ):
            data, held = fits.instrument(g, base, "nominal", 0, 5)
            data.sd = data.initial_sd.copy()
            fit = dict(theta=g.START, k2=331.1)
            before = fits.predict(data, held, fit, {})
            data.y[held] += 0.2
            data.sd[held] *= 3
            after = fits.predict(data, held, fit, {})
        np.testing.assert_array_equal(before, after)

    def test_both_times_and_masks_keep_the_same_orbits(self):
        from gravity.compact_binary.j0651.secondary.quadrature import geometry as g

        base = g.Photometry(DATA)
        for setting in fits.GRID["setting"]:
            seen = np.zeros(691, int)
            for fold in range(4):
                _, test = partition(base, fold, setting == "inclusive")
                for radius in (5, 7):
                    data, held = fits.instrument(g, base, setting, fold, radius)
                    self.assertTrue(np.array_equal(held, test))
                    self.assertFalse(any(held & data.use))
                seen += test
            np.testing.assert_array_equal(
                seen, np.ones(691) if setting == "inclusive" else base.use
            )

    def test_reject_one_changed_membership(self):
        from gravity.compact_binary.j0651.secondary.quadrature import geometry as g

        base = g.Photometry(DATA)
        base.use[:] = True
        with self.assertRaises(ValueError):
            partition(base, 0)
