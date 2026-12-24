"""Station timing offsets and drifts in the Mercury gravity counterexample."""

from fractions import Fraction as F
from unittest import TestCase

from gravity.orbits.mercury import station_calibration as stations
from simulator import evidence


class StationTiming(TestCase):
    def test_irregular_dates_cancel_arbitrary_affine_bias(self):
        dates = [0, 7, 20]
        residuals = [F(3), F(12), F(4)]
        contrast = stations.affine_contrast(dates, residuals)
        shifted = [
            r + 10**8 + t * F(7, 3) for r, t in zip(residuals, dates, strict=True)
        ]
        self.assertEqual(stations.affine_contrast(dates, shifted), contrast)
        self.assertEqual(contrast, F(173, 20))
        self.assertLessEqual(abs(contrast) / 2, max(map(abs, residuals)))

    def test_original_law_is_scored_against_the_same_two_way_times(self):
        (original,) = evidence.evaluate(case="mercury-linear-clock")
        (current,) = evidence.evaluate(case="mercury-range")
        self.assertEqual(
            (original["status"], original["standard"]["status"]), ("GAP", "PASS")
        )
        for r, other in zip(
            original["comparison"]["points"],
            current["comparison"]["points"],
            strict=True,
        ):
            self.assertEqual(
                (r["observed"], r["standard"]), (other["observed"], other["standard"])
            )
        controls = original["station_controls"]
        self.assertEqual(sum(r["passes"] for r in controls), 220)
        self.assertEqual(len(controls), 13)
        self.assertTrue(all(r["linear_clock_floor_m"] > 206 for r in controls))
        dss35 = next(r for r in controls if r["tx"] == r["rx"] == "35")
        self.assertGreater(dss35["linear_clock_floor_m"], 13867)
        self.assertLess(abs(dss35["gr_contrast_m"]), 3.46)
