import math
import unittest

from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap import (
    response,
)


class QuadrupoleOverlap(unittest.TestCase):
    def test_energy_normalized_published_modes_use_inertia_and_frequency(self):
        # A uniform sphere has a single quadrupole mode and exhausts the affine port.
        inertia, lambda2 = 0.4, 0.8
        norm = 15 * inertia / (4 * math.pi)
        q = math.sqrt(norm / (2 * lambda2))
        self.assertAlmostEqual(
            response.burkart_weight(q, math.sqrt(lambda2), inertia), 1
        )

    def test_static_compliance_bounds_any_positive_delayed_spectrum(self):
        weights = (0.85, 0.1, 0.05)
        times = (2.1, 10.2, 101.0)
        rms = math.sqrt(sum(w * t * t for w, t in zip(weights, times)))
        for omega in (0, 0.0001, 0.02, 0.08, 0.5):
            amp = response.port(omega, times, weights)
            self.assertGreaterEqual(amp.real + 1e-14, response.real_floor(omega, rms))
        self.assertAlmostEqual(
            response.rms_time(1.0, 0.4, 0.75), 2 * math.pi / math.sqrt(0.8)
        )
        with self.assertRaises(ValueError):
            response.port(1, (2, 4), (0.8, 0.4))

    def test_slow_fraction_includes_unobserved_modes(self):
        self.assertAlmostEqual(response.max_slow_share(5, 25), 0.04)
        self.assertEqual(response.max_slow_share(5, 1), 1)

    def test_published_overlaps_and_static_closure(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap import (
            orbits,
        )

        data = orbits.kernels()
        published = data["published"]
        self.assertEqual(published["count"], 500)
        self.assertLess(published["total_first_500"], published["all_g_upper"])
        self.assertLess(published["all_g_upper"], 0.0025)
        for key in ("corsico", "577", "581", "582", "secondary"):
            model = data[key]
            self.assertAlmostEqual(sum(model["weights"]), 1.0, places=12)
            direct = sum(
                t * t * w
                for t, w in zip(model["periods"], model["weights"], strict=True)
            )
            self.assertLess(
                abs(math.sqrt(direct) / model["rms_dimensionless"] - 1), 0.001
            )
        self.assertLess(
            abs(data["hydrogen_roots"][1]["log_g"] - data["track_log_g_at_10000"]), 0.02
        )
        self.assertGreater(
            abs(data["hydrogen_roots"][0]["log_g"] - data["track_log_g_at_10000"]), 0.3
        )

    def test_radio_bound_and_alternative_optical_measurement(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap import (
            orbits,
        )

        r = orbits.j0348()
        calibration = r["required_compliance"]
        self.assertGreater(calibration["minimum_rms_s"], 316)
        self.assertLess(calibration["maximum_available_rms_s"], 113)
        self.assertGreater(r["metrics"]["minimum_gap"], 6.8)
        self.assertGreater(r["standard"]["metrics"]["minimum_gap"], 7.8)
        low, high = r["metrics"]["observed_low"], r["metrics"]["observed_high"]
        for law in ("candidate", "reference"):
            self.assertLess(low, r["alternative_spectrum"][law] * 1e15)
            self.assertLess(r["alternative_spectrum"][law] * 1e15, high)
            self.assertTrue(
                r["enclosure"][law][0]
                <= r["edge_example"][law]
                <= r["enclosure"][law][1]
            )

    def test_eight_arrivals_and_adverse_journal_control(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap import (
            orbits,
        )

        r = orbits.arrivals()
        threshold = r["metrics"]["threshold"]
        self.assertEqual(len(r["comparison"]["points"]), 8)
        self.assertGreater(r["older_law"]["square_lower"], threshold)
        changes = r["ablations"]
        self.assertAlmostEqual(
            changes["old_storage_and_periods"]["chi_square"],
            r["older_law"]["nominal_square"],
        )
        self.assertAlmostEqual(
            changes["both"]["chi_square"], r["metrics"]["witness_square"]
        )
        for key in ("thermal_periods_only", "reciprocal_junction_only", "both"):
            self.assertLess(changes[key]["chi_square"], threshold)
        self.assertGreater(
            r["journal"]["best_any_constant_rate"], r["journal"]["threshold"]
        )

    def test_new_public_measurement_cases_use_both_calibrations(self):
        from simulator.evidence import evaluate

        for case, status in (
            ("j0348-overlap-radiation", "GAP"),
            ("j0651-overlap-radiation", "PASS"),
            ("j0651-overlap-arrivals", "PASS"),
        ):
            (r,) = evaluate(case=case)
            self.assertEqual(r["status"], status)
            self.assertEqual(r["standard"]["status"], status)
        (r,) = evaluate(case="j0651-overlap-radiation")
        lo, hi = r["metrics"]["observed_low"], r["metrics"]["observed_high"]
        witness = r["witnesses"][0]
        self.assertGreater(witness["static_candidate_outer"][0] * 1e12, lo)
        self.assertLess(witness["static_candidate_outer"][1] * 1e12, hi)
        carbon = r["carbon_velocity_example"]
        self.assertLess(carbon["masses"][1], 0.51)
        self.assertGreater(carbon["all_inertias_and_phases"][0], lo)
        self.assertLess(carbon["all_inertias_and_phases"][1], hi)
