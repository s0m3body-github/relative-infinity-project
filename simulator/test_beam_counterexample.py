"""Distance, energy and count bounds for field-free atomic decay."""

import unittest
from fractions import Fraction as F

from quantum.electron_current.radiation.beam_test import records as beam


class BeamTest(unittest.TestCase):
    def test_energy_inversion_and_speed_mixture(self):
        tau = F("0.8")
        distance = F("1.77")
        cap = beam.survival_limit(distance, tau, 130)
        self.assertLess(float(cap.high), 0.02)
        for low_speed_weight in (0, F(1, 3), 1):
            slow = beam.survival_limit(distance, tau, 85)
            mixture = slow * low_speed_weight + cap * (1 - low_speed_weight)
            self.assertLessEqual(mixture.low, cap.high)
        self.assertLessEqual(beam.required_energy(distance, tau, cap.low).low, 130)
        self.assertGreaterEqual(beam.required_energy(distance, tau, cap.high).high, 130)

    def test_count_bound_and_background(self):
        self.assertEqual(beam.count_interval(0), (0, 16))
        low, high = beam.count_interval(100)
        self.assertLess(low, 100)
        self.assertGreater(high, 100)
        rows = [(F(".30"), 15606, 163), (F("1.0"), 1385, 97)]
        raw, lo, hi = beam.endpoint_ratio(rows)
        self.assertEqual(raw, F(1288, 15443))
        self.assertLess(lo, raw)
        self.assertGreater(hi, raw)
        self.assertEqual(
            beam.endpoint_ratio([(z, a, b) for z, a, b in rows] + [rows[-1]])[0], raw
        )

    def test_raw_scans_and_common_speed(self):
        data = beam.scan_results()
        new = [r for r in data if r["run"] != "T18"]
        self.assertEqual(len(new), 15)
        self.assertEqual(sum(r["positions"] for r in new), 67)
        self.assertTrue(all(r["minimum_extra_keV"] > 260 for r in new))
        # T22 set 6B also misses for the ordinary model at the quoted beat speed.
        self.assertEqual(
            [(r["run"], r["set"]) for r in new if not r["reference_inside"]],
            [("T22", "6B")],
        )
        for run in {r["run"] for r in new}:
            same_run = [r for r in new if r["run"] == run]
            self.assertLess(
                max(r["reference_speed_low_cm_ns"] for r in same_run),
                min(r["reference_speed_high_cm_ns"] for r in same_run),
            )
        self.assertTrue(all(not r["extra_inside"] for r in new))
        self.assertTrue(all(r["reference_inside_at_setting"] for r in new))
        self.assertTrue(all(not r["extra_inside_at_setting"] for r in new))
