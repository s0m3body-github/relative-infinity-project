"""Binding-energy transport from hydrogen clocks, including unresolved radial interactions."""

import unittest
from fractions import Fraction as F


class HydrogenHeight(unittest.TestCase):
    def test_two_optical_steps_and_the_continuum(self):
        from gravity.material_universality.charged_binding.hydrogen_height.response import (
            spectrum,
        )

        r = spectrum(F(4))
        self.assertEqual(r["one_s"], F(1, 27))
        self.assertEqual(r["measured_fraction"], F(35, 36))
        self.assertEqual(
            (1 - r["weight"]) * r["optical_12"] + r["weight"] * r["optical_26"],
            r["ionization"],
        )
        self.assertTrue(F(27, 100) < r["weight"] < F(271, 1000))

    def test_all_short_positive_mixtures_and_signed_counterexample(self):
        from gravity.material_universality.charged_binding.hydrogen_height.response import (
            blind_profile,
            cone_certificate,
        )

        proof = cone_certificate()
        self.assertTrue(all(v > 0 for v in proof["positive_coefficients"]))
        self.assertEqual(proof["upper_weight"], F(8, 29))
        r = blind_profile()
        self.assertEqual(r["optical_12"], 0)
        self.assertEqual(r["optical_26"], 0)
        self.assertEqual(r["maser_rational"], 0)
        self.assertEqual(r["maser_log"], 0)
        self.assertNotEqual(r["ionization"], 0)
        self.assertGreaterEqual(min(r["inverse_ranges"]), 2)

    def test_maser_responds_to_the_change_in_probability_at_the_origin(self):
        from gravity.material_universality.charged_binding.hydrogen_height.response import (
            hyperfine_interval,
        )

        low, high = hyperfine_interval(F(4))
        self.assertLess(high - low, F(1, 10**18))
        self.assertTrue(-0.231 < float(low) < -0.228)

    def test_measurement_transfer_and_drift_control(self):
        from gravity.material_universality.charged_binding.hydrogen_height.records import (
            analysis,
        )

        r = analysis()
        self.assertLess(r["optical"]["late_hz"], 0)
        self.assertGreater(r["optical"]["free_drift_se"], r["optical"]["slope_se"])
        self.assertTrue(0 < r["joint"]["threshold_se"] < 0.1)
        self.assertTrue(r["six_p"]["cycle_count"] > 30)

    def test_scans_and_shared_spring_anchor(self):
        from gravity.material_universality.charged_binding.hydrogen_height.records import (
            analysis,
        )

        result = analysis()["six_p"]
        self.assertEqual((result["scan_count"], result["cycle_count"]), (815, 67))
        self.assertTrue(70 < result["max_difference_hz"] < 75)
        self.assertLess(result["contrasts"][0]["pull"], -2.3)
        self.assertGreater(result["covariance"][0][1], 0)
        self.assertEqual(result["covariance"][0][2], 0)
        self.assertGreater(result["within_setting"]["se"], result["slope_se"])
        self.assertGreater(result["joint_chi2"], 5)
        self.assertLess(result["joint_chi2"], 7.815)

    def test_restricted_spin_law_and_universal_limit(self):
        from gravity.material_universality.charged_binding.hydrogen_height.records import (
            analysis,
        )
        from gravity.material_universality.charged_binding.hydrogen_height.response import (
            scalar_slopes,
        )

        self.assertEqual(set(scalar_slopes().values()), {0})
        self.assertEqual(scalar_slopes(F(1, 5))["maser"], F(4, 5))
        fit = analysis()["restricted"]
        self.assertLess(fit["threshold"]["se"], analysis()["joint"]["threshold_se"])

    def test_blind_interaction_predicts_a_high_rydberg_signal(self):
        from gravity.material_universality.charged_binding.hydrogen_height.response import (
            blind_rydberg,
        )

        for n in (20, 24):
            r = blind_rydberg(n)
            self.assertGreater(r["lower_ratio"], 3)
            self.assertLess(r["upper_ratio"], 5)
            self.assertLess(r["lower_ratio"], r["upper_ratio"])

    def test_archived_preparation_controls(self):
        from gravity.material_universality.charged_binding.hydrogen_height.records import (
            analysis,
        )

        r = analysis()["six_p"]["preparation_fit"]
        self.assertLess(r["slope"]["se"], 0.03)
        self.assertTrue(r["power_hz_per_w"]["se"] > 0)
        self.assertTrue(r["detuning_hz_per_khz"]["se"] > 0)

    def test_signed_shape_error_budget_is_outward(self):
        from gravity.material_universality.charged_binding.hydrogen_height.response import (
            signed_envelope,
            spectrum,
        )

        bound = signed_envelope(4)
        self.assertLess(bound["upper"], F(1, 1000))
        self.assertLessEqual(bound["lower"] ** 2, bound["radius_squared"])
        self.assertGreaterEqual(bound["upper"] ** 2, bound["radius_squared"])
        for b in (4, 8, 12, 100):
            s = spectrum(b)
            remainder = (
                s["ionization"]
                - (1 - bound["weight"]) * s["optical_12"]
                - bound["weight"] * s["optical_26"]
            )
            self.assertLessEqual(abs(remainder), bound["upper"])

    def test_equal_level_shifts_leave_an_arbitrary_finite_ladder_open(self):
        from gravity.material_universality.charged_binding.hydrogen_height.response import (
            equal_shifts,
        )

        r = equal_shifts(((1, 0), (2, 0), (6, 1), (3, 0), (8, 2)))
        self.assertEqual(len(set(r["level_shifts"])), 1)
        self.assertNotEqual(r["level_shifts"][0], 0)
        self.assertEqual(sum(abs(v) for v in r["weights"]), 1)
        self.assertTrue(all(2 < b < 4 for b in r["inverse_ranges"]))

    def test_seasonal_rydberg_readout_uses_measured_carrier(self):
        from gravity.material_universality.charged_binding.hydrogen_height.study import (
            rydberg_swing,
        )

        lo, hi = rydberg_swing()
        self.assertTrue(1050 < float(lo) < float(hi) < 1090)
