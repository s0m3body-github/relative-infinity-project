import unittest
from math import pi, sin
from fractions import Fraction as Q
from unittest.mock import patch
from foundations.local_dynamics.motion_phase.chip import (
    closure as chip,
    gains,
    populations,
)
from foundations.local_dynamics.motion_phase.polarization import meridian, selection


class ChipExchange(unittest.TestCase):
    def test_exact_gain_witnesses_and_short_pulse_bound(self):
        lo, hi, coeffs, maximum = gains.certificate()
        self.assertLess(lo, hi)
        self.assertTrue(all(v > 0 for v in coeffs))
        self.assertLess(maximum, 0)
        self.assertEqual(gains.weak_pulse_imbalance_bound(Q(1, 4)), Q(1, 95))

    def test_population_bin_extrema_and_target_exclusion(self):
        self.assertEqual(populations.resonant_interval(Q(1, 8), Q(5, 8)), (0, 1))
        for b in range(1, 63):
            lo, hi = populations.bin_interval(b, b)
            for frac in (0, 0.5, 1):
                cycles = (
                    float((b + frac) * populations.BIN_G)
                    * chip.rate_per_gauss("pi_z", True)
                    * 0.02
                )
                self.assertLessEqual(float(lo), sin(pi * cycles) ** 2)
                self.assertGreaterEqual(float(hi), sin(pi * cycles) ** 2)
        row = next(r for r in populations.readings() if 0 < r["movie_bin"] < 63)
        pred = populations.forecast(row)["hajduch"]
        self.assertEqual(pred, populations.forecast(dict(row, pi_z=0))["hajduch"])

    def test_mixture_when_the_pulse_area_doubles(self):
        # Two samples with the same mean at t attain opposite bounds at 2t.
        self.assertEqual(populations.doubled_population(Q(1, 2), Q(1, 4)), 1)
        self.assertEqual(populations.doubled_population(Q(1, 2), Q(1, 2)), 0)
        values = [Q(1, 9), Q(2, 5), Q(5, 8)]
        first = sum(values) / len(values)
        second = sum(v * v for v in values) / len(values)
        self.assertEqual(
            populations.doubled_population(first, second),
            sum(4 * v * (1 - v) for v in values) / len(values),
        )
        self.assertEqual(populations.strong_fraction_lower(Q(1, 16)), 0)
        self.assertEqual(populations.strong_fraction_lower(Q(1)), 1)

    def test_four_forecasts_use_only_the_other_three_fields(self):
        for row in chip.grid(chip.readings()):
            if not chip.complete(row):
                continue
            for target in chip.FIELDS:
                score = chip.compare(row, target)
                ref = chip.compare(row, target, True)
                other = chip.compare(dict(row, **{target: 63}), target)
                self.assertEqual(score["prediction_khz"], other["prediction_khz"])
                if score["prediction_khz"] is None:
                    self.assertIsNone(ref["prediction_khz"])
                else:
                    self.assertAlmostEqual(
                        score["prediction_khz"], ref["prediction_khz"], places=10
                    )
            self.assertTrue(chip.sum_check(row)[1])

    def test_target_scan_cannot_calibrate_meridian_prediction(self):
        pred, *_ = meridian.target()
        points = selection.readings()
        for r in points:
            if (r["axis"], r["q"]) != ("z", "-1"):
                r["effective_khz"] = "999"
        with patch.object(selection, "readings", return_value=points):
            self.assertEqual(meridian.target()[0], pred)
            self.assertAlmostEqual(meridian.target(True)[0], pred, places=12)
