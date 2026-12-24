"""Solar transport of the hydrogen threshold through the dated 8D campaign."""

import unittest
from fractions import Fraction as F


class RydbergTransport(unittest.TestCase):
    def test_exact_ladder_and_weakly_penetrating_remainder(self):
        from gravity.material_universality.charged_binding.rydberg_transport.response import (
            LEVELS,
            observations,
            upper_transfer,
        )

        for i in range(len(LEVELS)):
            shifts = [F(j == i) for j in range(len(LEVELS))]
            optical, target = observations(shifts, common=F(5, 6))
            approx, rest = upper_transfer(optical, shifts[2], shifts[3])
            self.assertEqual(approx + rest, target)
            if i < 2:
                self.assertEqual(rest, 0)

    def test_previous_null_is_measurable_and_new_null_survives(self):
        from gravity.material_universality.charged_binding.rydberg_transport.response import (
            blind_tests,
        )

        old, new = blind_tests()
        self.assertEqual(old["responses"][:2], [0, 0])
        self.assertTrue(3 < old["responses"][2] / old["threshold"] < 5)
        self.assertEqual(new["responses"], [0, 0, 0])
        self.assertEqual(new["hyperfine"], [0, 0])
        self.assertNotEqual(new["threshold"], 0)
        self.assertEqual(sum(map(abs, new["weights"])), 1)

    def test_signed_envelopes_use_outward_bounds(self):
        from gravity.material_universality.charged_binding.hydrogen_height.response import (
            signed_envelope,
        )
        from gravity.material_universality.charged_binding.rydberg_transport.response import (
            envelopes,
            exponential_observations,
        )

        radius = envelopes(F(4))
        self.assertLess(radius["upper"], signed_envelope(4)["lower"])
        self.assertEqual(sum(radius["weights"]), 1)
        self.assertLessEqual(radius["lower"] ** 2, radius["squared"])
        self.assertGreaterEqual(radius["upper"] ** 2, radius["squared"])
        for q in (4, 5, 8, 24):
            optical, target = exponential_observations(F(q))
            error = target - sum(
                a * b for a, b in zip(radius["weights"], optical, strict=True)
            )
            self.assertLessEqual(abs(error), radius["upper"])

    def test_dated_frequency_field_and_shared_anchor(self):
        from gravity.material_universality.charged_binding.rydberg_transport.records import (
            analysis,
        )

        r = analysis()
        self.assertEqual([b["n"] for b in r["batches"]], [7, 2, 8])
        self.assertAlmostEqual(r["pooled"]["se"], 1.20, delta=0.015)
        self.assertAlmostEqual(r["pooled"]["reduced_chi2"], 1.05, delta=0.02)
        self.assertAlmostEqual(
            r["contrast_covariance"][0][1], r["batches"][0]["se"] ** 2
        )
        for b, published in zip(r["batches"], (0.368, 0.641, 0.572), strict=True):
            self.assertAlmostEqual(b["field_v_m"], published, delta=0.002)
        self.assertGreater(r["fits"]["free_batches"]["se"], r["fits"]["nominal"]["se"])
        self.assertGreater(r["fits"]["free_drift"]["se"], r["fits"]["nominal"]["se"])

    def test_power_model_replays_the_same_seventeen_scans_days(self):
        from gravity.material_universality.charged_binding.rydberg_transport.records import (
            analysis,
        )

        r = analysis()
        self.assertLess(r["power_check"]["max_publication_difference_khz"], 0.25)
        self.assertGreater(r["fits"]["numerical_power_model"]["se"], 0)
        self.assertLess(
            abs(
                r["fits"]["numerical_power_model"]["value"]
                - r["fits"]["nominal"]["value"]
            ),
            r["fits"]["nominal"]["se"],
        )

    def test_two_arbitrary_upper_states_and_circular_decay(self):
        from gravity.material_universality.charged_binding.dynamics import short_range
        from gravity.material_universality.charged_binding.rydberg_transport.response import (
            circular_bound,
            upper_weights,
        )

        self.assertEqual(upper_weights(6, 8), (F(-9, 7), F(16, 7)))
        for n in (3, 5, 8):
            self.assertEqual(circular_bound(n, F(4)), short_range((n, n - 1), F(1, 4)))
        self.assertLess(circular_bound(8, F(2)), F(1, 10**15))

    def test_undated_s_states_recover_published_mean_errors_and_retain_scatter_difference(
        self,
    ):
        from gravity.material_universality.charged_binding.rydberg_transport.records import (
            series_checks,
        )

        series = series_checks()
        self.assertEqual(sum(b["n"] for b in series), 48)
        for b, error, scatter in zip(
            series, (1.90, 1.89, 2.05), (1.125, 0.876, 1.072), strict=True
        ):
            self.assertAlmostEqual(b["se"], error, delta=0.006)
            self.assertAlmostEqual(b["reduced_chi2"], scatter, delta=0.001)
            self.assertGreater(abs(b["reduced_chi2"] - b["published_chi2"]), 0.02)

    def test_one_sign_mixtures_forecast_8d_and_bracket_the_threshold(self):
        from gravity.material_universality.charged_binding.rydberg_transport.response import (
            exponential_observations,
            one_sign_transfers,
        )

        proof = one_sign_transfers()
        self.assertGreater(proof["positive_coefficients"], 0)
        for scale in (1, -3):
            samples = [exponential_observations(F(q)) for q in (2, 4, 17, 1000)]
            o, p, d = [
                sum(scale * (i + 1) * s[0][j] for i, s in enumerate(samples))
                for j in range(3)
            ]
            target = sum(scale * (i + 1) * s[1] for i, s in enumerate(samples))
            for value, name in (
                ((d - o) / (p - o), "forecast"),
                ((target - o) / ((p + 2 * d) / 3 - o), "threshold"),
            ):
                lo, hi = proof[name]
                self.assertLessEqual(lo, value)
                self.assertLessEqual(value, hi)

    def test_matched_material_excitation_and_caesium_work(self):
        from gravity.material_universality.charged_binding.rydberg_transport.records import (
            excitation_transport,
        )

        r = excitation_transport((0.01, 0.001), (0.01, 0.002))
        self.assertAlmostEqual(r["slope"]["value"], 0.01)
        self.assertTrue(0.9843 < r["energy_coverage"] < 0.9845)
        self.assertTrue(1.42e-8 < r["excitation_mass_fraction"] < 1.44e-8)
        self.assertAlmostEqual(
            r["excess_weight_fraction"]["value"] / r["excitation_mass_fraction"], 0.01
        )

    def test_joint_record_keeps_signed_residuals_and_the_july_covariance(self):
        from simulator.evidence import evaluate

        (case,) = evaluate(case="hydrogen-8d-seasonal-line")
        self.assertEqual((case["status"], case["standard"]["status"]), ("PASS", "PASS"))
        self.assertAlmostEqual(case["metrics"]["chi2_2"], 2.54, delta=0.02)
        for point in case["comparison"]["points"]:
            self.assertLess(point["hajduch_minus_observed"], 0)
            self.assertEqual(point["hajduch_minus_standard"], 0)

    def test_calendar_window_and_line_center_controls(self):
        from gravity.material_universality.charged_binding.rydberg_transport.records import (
            analysis,
            interpretation,
        )

        r = analysis()
        margin = r["calendar_window"]["max_slope_change"]
        self.assertTrue(0 < margin < r["fits"]["nominal"]["se"])
        for name in ("local_midnight_start", "local_midnight_end"):
            self.assertLess(
                abs(r["fits"][name]["value"] - r["fits"]["nominal"]["value"]), margin
            )
        t = interpretation()
        self.assertLess(t["by_control"]["nominal"]["one_sign_95"][1], 0)
        self.assertGreater(
            t["by_control"]["numerical_power_model"]["one_sign_95"][1], 0
        )
        self.assertGreater(t["earlier_controls"]["free_6p_run_b"][1], 0)

    def test_independent_paris_anchor_and_angular_interval(self):
        from gravity.material_universality.charged_binding.rydberg_transport.records import (
            repeated_lines,
        )
        from simulator.evidence import evaluate

        r = repeated_lines()
        self.assertAlmostEqual(r["splitting_change_khz"], -2.95, places=7)
        self.assertAlmostEqual(r["covariance"][0][1], 0.4532 * 8.6 * 6.4)
        self.assertLess(r["joint_chi2"], 5.991)
        self.assertLess(r["8d_rounding_pull_range"][0], 1.96)
        self.assertGreater(r["8d_rounding_pull_range"][1], 1.96)
        (case,) = evaluate(case="hydrogen-8s-8d-repetition")
        self.assertEqual((case["status"], case["standard"]["status"]), ("GAP", "GAP"))
