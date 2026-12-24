"""Reversal spectroscopy and the material response sampled by the York experiment."""

import unittest
from fractions import Fraction as F


class LambTransport(unittest.TestCase):
    def test_matched_reversals_remove_common_frequency_dependent_phase(self):
        from gravity.material_universality.charged_binding.lamb_transport.spectra import (
            crossing,
        )

        frequencies = (908.5, 909.25, 910.0, 911.5)

        def spectrum(orientation):
            return {
                f: (
                    0.32 - 0.07 * (f - 910) + orientation * 0.115 * (f - 909.8725),
                    0.006 + 0.001 * i,
                )
                for i, f in enumerate(frequencies)
            }

        direct, reverse = spectrum(1), spectrum(-1)
        result = crossing(direct, reverse)
        self.assertAlmostEqual(result.offset_khz, 872.5)
        self.assertAlmostEqual(result.slope, 0.115)
        self.assertAlmostEqual(result.reduced_chi2, 0)
        self.assertGreater(result.error_khz, 0)
        with self.assertRaises(ValueError):
            crossing(direct, {k: v for k, v in reverse.items() if k != 910.0})

    def test_every_published_zero_crossing_and_error_is_recovered(self):
        from gravity.material_universality.charged_binding.lamb_transport.spectra import (
            audit,
            reversals,
        )

        result = audit()
        self.assertEqual(len(reversals()), 116)
        self.assertEqual(result["settings"], 18)
        self.assertEqual(result["grid_sizes"], {21: 12, 36: 1, 41: 103})
        self.assertLess(result["max_centre_difference_khz"], 0.051)
        self.assertLess(result["max_error_difference_khz"], 0.051)
        self.assertLess(result["max_reduced_chi2_difference"], 0.0052)

    def test_positive_emission_gap_and_exact_seven_term_counterexample(self):
        from gravity.material_universality.charged_binding.lamb_transport.response import (
            gain,
            blind_extension,
        )
        from gravity.material_universality.charged_binding.rydberg_transport.response import (
            blind_tests,
        )

        p = blind_tests()[1]
        self.assertTrue(F(13007, 100) < gain(p) < F(13008, 100))
        p = blind_extension()
        self.assertEqual(gain(p), 0)
        self.assertEqual(p["clock_terms"], [0] * 5)
        self.assertNotEqual(p["threshold"], 0)
        self.assertEqual(sum(map(abs, p["weights"])), 1)

    def test_within_setting_fit_is_invariant_to_offsets_and_predictor_origin(self):
        from gravity.material_universality.charged_binding.lamb_transport.records import (
            fixed_effects,
        )

        # (group, predictor, measured frequency, one-sigma error, days).
        rows = [
            ("A", 1, 3, 1, 0),
            ("A", 3, 7, 1, 2),
            ("B", -1, 987, 1, 2),
            ("B", 5, 999, 1, 1),
        ]
        m = fixed_effects(rows)
        self.assertAlmostEqual(m["slope"], 2)
        self.assertAlmostEqual(m["se"] ** 2, 1 / 20)
        self.assertEqual(m["dof"], 1)
        shifted = [
            (k, x + 17, y + (40 if k == "B" else -5), e, d) for k, x, y, e, d in rows
        ]
        self.assertAlmostEqual(fixed_effects(shifted)["slope"], m["slope"])
        self.assertAlmostEqual(fixed_effects(rows, drift=True)["slope"], 2)
        with self.assertRaises(ValueError):
            fixed_effects([(k, 0, y, e, t) for k, x, y, e, t in rows])

    def test_late_minus_early_observations_keep_the_march_anchor_covariance(self):
        from gravity.material_universality.charged_binding.lamb_transport.records import (
            analysis,
        )
        from simulator.evidence import evaluate

        result = analysis()
        contrasts = result["contrasts"]
        self.assertEqual(
            [(r["early_pairs"], r["late_pairs"]) for r in contrasts],
            [(11, 3), (2, 2), (2, 1)],
        )
        self.assertTrue(all(r["delta_u"] > 0 for r in contrasts))
        self.assertTrue(contrasts[1]["observed_khz"] < -6)
        self.assertTrue(abs(contrasts[2]["observed_khz"]) < 1)
        cov = result["contrast_covariance_khz2"]
        self.assertEqual(cov[0][1], 0)
        self.assertGreater(cov[1][2], 0)
        self.assertAlmostEqual(cov[1][2], cov[2][1])
        (record,) = evaluate("ideal", "hydrogen-lamb-season")
        self.assertEqual(len(record["comparison"]["points"]), 3)
        for p in record["comparison"]["points"]:
            self.assertEqual(p["hajduch_minus_standard"], 0)
            self.assertEqual(p["standard_minus_observed"], -p["observed"])

    def test_spin_response_recovers_independent_ground_contact_and_both_n2_states(self):
        from gravity.material_universality.charged_binding.hydrogen_height.response import (
            hyperfine_interval,
        )
        from gravity.material_universality.charged_binding.lamb_transport.spin import (
            spin_kernel,
            spin_gains,
        )

        for b in (F(5, 2), F(4), F(9)):
            lo, hi = spin_kernel((1, 0), b)
            ref_lo, ref_hi = hyperfine_interval(b)
            self.assertTrue(lo <= ref_hi and ref_lo <= hi)
            self.assertLess(hi - lo, F(1, 10**22))
        for level, reference in [((2, 0), -0.14808418745), ((2, 1), -0.02872032211)]:
            lo, hi = spin_kernel(level, F(4))
            self.assertAlmostEqual(float((lo + hi) / 2), reference, places=10)
        values = spin_gains()
        self.assertTrue(130 < values["six_total"][0] <= values["six_total"][1] < 131)
        self.assertLess(abs(values["seven_total"][1]), 1)
        self.assertTrue(
            0.99
            < values["retained_threshold_fraction"][0]
            <= values["retained_threshold_fraction"][1]
            < 1.01
        )

    def test_finite_coupling_bound_uses_the_variance_and_a_radial_spectral_gap(self):
        from gravity.material_universality.charged_binding.lamb_transport.finite import (
            energy_remainder,
            line_remainder_khz,
        )
        from gravity.material_universality.charged_binding.rydberg_transport.response import (
            blind_tests,
        )

        profile = blind_tests()[1]
        self.assertEqual(energy_remainder((2, 0), F(0), profile), 0)
        self.assertEqual(
            energy_remainder((2, 1), F(1, 800), profile),
            energy_remainder((2, 1), F(-1, 800), profile),
        )
        self.assertTrue(0 < line_remainder_khz(F(1, 600), profile) < 3)
        with self.assertRaises(ValueError):
            energy_remainder((2, 1), F(1, 2), profile)

    def test_ground_curvature_certificate_keeps_separation_measurable_at_finite_strength(
        self,
    ):
        from gravity.material_universality.charged_binding.lamb_transport.finite import (
            ground_curvature,
            ground_remainder,
        )
        from gravity.material_universality.charged_binding.rydberg_transport.response import (
            blind_tests,
        )

        profile = blind_tests()[1]
        lower, upper = ground_curvature()
        self.assertTrue(0 < lower <= upper < F(6, 10**10))
        self.assertTrue(lower < F(277049, 10**15))
        self.assertTrue(upper > F(277047, 10**15))
        strength = F(1, 600)
        self.assertLess(
            ground_remainder(strength), abs(strength * profile["threshold"]) / 100
        )

    def test_independent_power_controls_on_same_carriers_and_speed_campaign(self):
        from gravity.material_universality.charged_binding.lamb_transport.controls import (
            calibrations,
            at_ratio,
        )

        # A fixed detector response uses the two bracketing powers and their measured voltages.
        points = [(-12, 0.8, 0.01, -0.14), (-10, 0.6, 0.02, -0.20)]
        dbm, voltage, error = at_ratio(points, 0.7)
        self.assertAlmostEqual(dbm, -11)
        self.assertAlmostEqual(voltage, -0.17)
        self.assertGreater(error, 0)
        data = calibrations()
        self.assertEqual(len(data["power_changes"]), 8)
        self.assertTrue(all(r["matched_carriers"] == 41 for r in data["power_changes"]))
        self.assertEqual(
            data["matched_speed_pairs"], [["180518-141835", "180518-135642"]]
        )

    def test_waveguide_reassembly_releases_the_two_months_long_contrasts(self):
        from gravity.material_universality.charged_binding.lamb_transport.records import (
            analysis,
        )
        from gravity.material_universality.charged_binding.lamb_transport.spectra import (
            installations,
        )

        visits = installations()
        self.assertEqual([x["separation_cm"] for x in visits], [4, 6, 5, 4, 7, 4])
        fits = analysis()["fits"]
        self.assertLess(
            fits["visit_repeat_scatter"]["information"],
            0.02 * fits["repeat_scatter"]["information"],
        )
        self.assertLess(
            fits["day_formal"]["information"], fits["visit_formal"]["information"]
        )

    def test_return_offset_cancels_from_the_two_field_double_difference(self):
        from gravity.material_universality.charged_binding.lamb_transport.records import (
            analysis,
        )

        d = analysis()["double_difference"]
        self.assertAlmostEqual(d["observed_khz"], 10.79668, places=4)
        self.assertTrue(15 < d["target_khz"] < 17)
        self.assertTrue(0 < d["slope"] < 0.001)
        self.assertLess(d["formal_se"], d["repeat_se"])
        for drift in (-105, 61):
            self.assertAlmostEqual(
                (4.133977379 + drift) - (-6.662699044 + drift), d["observed_khz"]
            )

    def test_local_frequency_scale_and_conservative_excitation_weight(self):
        from gravity.material_universality.charged_binding.lamb_transport.records import (
            local_transport,
        )

        d = local_transport()
        self.assertAlmostEqual(d["repeat_scatter"]["apsidal_khz"], 0.533, delta=0.005)
        self.assertAlmostEqual(d["repeat_scatter"]["apsidal_se_khz"], 6.54, delta=0.01)
        self.assertTrue(
            8e-11 < d["repeat_scatter"]["excess_weight_se_over_hydrogen_mass"] < 1e-10
        )
        self.assertTrue(d["visit_repeat_scatter"]["apsidal_se_khz"] > 65)

    def test_complementary_3s_line_and_shared_paris_light_shift(self):
        from gravity.material_universality.charged_binding.lamb_transport.optical import (
            comparison,
        )
        from simulator.evidence import evaluate

        d = comparison()
        self.assertAlmostEqual(d["observed_khz"], -5.6)
        self.assertAlmostEqual(d["se_khz"] ** 2, 4.9**2 + 4.3**2 - 2 * 3.0 * 3.5)
        self.assertTrue(3.38 < d["six_gain"] < 3.39)
        self.assertTrue(60 < d["york_null_gain"] < 61)
        (record,) = evaluate("ideal", "hydrogen-3s-low-pressure-repeat")
        self.assertAlmostEqual(
            record["comparison"]["points"][0]["hajduch_minus_observed"], 5.6
        )

    def test_finite_phase_readout_cancels_the_lapse_and_retains_an_intrinsic_line_change(
        self,
    ):
        from gravity.material_universality.charged_binding.lamb_transport.response import (
            local_line_change,
        )

        early, late = F(-1, 1000), F(2, 1000)
        self.assertEqual(local_line_change(early, late, 909872, 0), 0)
        self.assertEqual(local_line_change(early, late, 909872, F(17, 3)), F(17, 1000))
        self.assertEqual(local_line_change(late, early, 909872, F(17, 3)), -F(17, 1000))
