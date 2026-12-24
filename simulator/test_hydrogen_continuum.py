"""Energy conservation at the solar Lyman limit and laboratory ionization strengths."""

import unittest
from fractions import Fraction as F
from math import exp


class HydrogenContinuum(unittest.TestCase):
    def test_scattering_moment_has_a_finite_tail_and_threshold_limit(self):
        from gravity.material_universality.charged_binding.hydrogen_continuum.atomic import (
            moment_interval,
        )

        lo, hi, n = moment_interval(F(0), F(1, 10**11))
        self.assertLess(float(lo), 12 * exp(-2))
        self.assertGreater(float(hi), 12 * exp(-2))
        self.assertLessEqual(hi - lo, F(1, 10**11))
        self.assertGreater(n, 0)
        with self.assertRaises(ValueError):
            moment_interval(F(1), F(1, 10**6))

    def test_absolute_cross_sections_and_continuum_normalization(self):
        from gravity.material_universality.charged_binding.hydrogen_continuum.atomic import (
            cross_section,
            stobbe,
        )

        for k2 in (F(0), F(1, 500), F(1, 8), F(1, 2)):
            lo, hi, _ = cross_section(k2)
            self.assertLess(float(lo), stobbe(k2))
            self.assertGreater(float(hi), stobbe(k2))
            self.assertLess(float(hi - lo), 1e-6)
        self.assertTrue(6.29 < stobbe(0) < 6.33)

    def test_same_transport_and_opposite_limits(self):
        from gravity.material_universality.charged_binding.hydrogen_continuum.transport import (
            energy_bracket,
            secant,
        )

        ratio = energy_bracket(F(938), F(914), F(9095, 10))
        self.assertEqual(ratio, (F(938, 914), F(9380, 9095)))
        self.assertEqual(ratio, energy_bracket(F(938) * 3, F(914) * 3, F(9095, 10) * 3))
        lower, upper = secant(ratio, (F(36, 35), F(36, 35)), (F(-2, 10**6), F(-2, 10**6)))
        self.assertLess(lower, 0)
        self.assertGreater(upper, 0)
        wide = secant(ratio, (F(102, 100), F(104, 100)), (F(-22, 10**7), F(-20, 10**7)))
        self.assertLess(wide[0], lower)
        self.assertGreater(wide[1], upper)

    def test_measured_solar_bracket_and_independent_quiet_sun(self):
        from gravity.material_universality.charged_binding.hydrogen_continuum.records import (
            solar,
        )

        r = solar()
        self.assertTrue(910 < r["laboratory_edge_A"] < 912)
        self.assertEqual(len(r["quiet_sun"]), 2)
        for epoch in r["quiet_sun"]:
            self.assertTrue(937.7 < epoch["reference_A"] < 938)
            self.assertTrue(913.9 < epoch["bound_A"] < 914.4)
            self.assertGreater(epoch["blue_band_mean"], 0)
            self.assertLess(epoch["coefficient"][0], 0)
            self.assertGreater(epoch["coefficient"][1], 0)

    def test_lab_keeps_the_extrapolated_threshold_out_of_the_score(self):
        from gravity.material_universality.charged_binding.hydrogen_continuum.records import (
            lab_report,
        )

        r = lab_report()
        points = r["comparison"]["points"]
        self.assertEqual(len(points), 19)
        self.assertEqual(len({p["setting"] for p in points}), 19)
        self.assertLess(points[0]["hajduch_minus_standard"], 1e-5)
        self.assertEqual((r["status"], r["standard"]["status"]), ("GAP", "GAP"))

    def test_solar_line_shape_and_transfer_uncertainties_are_separate(self):
        from gravity.material_universality.charged_binding.hydrogen_continuum.records import (
            solar,
        )
        from gravity.material_universality.charged_binding.hydrogen_continuum.transport import (
            energy_bracket,
            secant,
        )

        nominal = energy_bracket(938, 914, 909)
        wide = energy_bracket(
            938, 914, 909, wavelength_error="0.05", relative_shift="0.0001", energy_error="0.0002"
        )
        self.assertLess(wide[0], nominal[0])
        self.assertGreater(wide[1], nominal[1])
        with self.assertRaises(ValueError):
            secant(nominal, (1, 1), (-1, 0))
        data = solar()
        for row in data["quiet_sun"]:
            self.assertGreater(row["blue_band_mean"], row["red_band_mean"])
            self.assertLess(row["two_laboratory_limits"][0], row["coefficient"][0])
            self.assertGreater(row["two_laboratory_limits"][1], row["coefficient"][1])
        self.assertEqual(len(data["series_check"]["held_out"]), 2)

    def test_endpoint_data_leave_local_slope_free_even_for_positive_energy(self):
        from gravity.material_universality.charged_binding.hydrogen_continuum.transport import (
            endpoint_family,
        )

        for amplitude in (-1000, 0, 1234):
            baseline, slope = endpoint_family(0, F(-1, 500000), 3, amplitude)
            far, _ = endpoint_family(F(-1, 500000), F(-1, 500000), 3, amplitude)
            self.assertEqual(baseline, 1)
            self.assertEqual(far, 1 - F(3, 500000))
            self.assertEqual(slope, 3 + amplitude)

    def test_matched_reference_work_and_the_optically_invisible_profile(self):
        from gravity.material_universality.charged_binding.hydrogen_continuum.records import (
            blind_gain,
            matched_work,
        )

        self.assertEqual(matched_work(F(3, 2), 1, 7, 5), F(35, 2))
        self.assertEqual(matched_work(F(3, 2), F(3, 2), 7, 5), 0)
        self.assertEqual(blind_gain(), 1)

    def test_shock_error_conventions_and_signed_inequalities(self):
        from gravity.material_universality.charged_binding.hydrogen_continuum.records import (
            lab_report,
            solar_report,
        )

        lab = lab_report()
        self.assertEqual(
            [
                p["setting"]
                for p in lab["comparison"]["points"]
                if abs(p["observed"] / p["hajduch"] - 1) > 0.20
            ],
            ["712 Å"],
        )
        self.assertEqual(lab["metrics"]["outside_reading_envelope_count"], 0)
        r = solar_report()
        self.assertEqual(r["status"], "PASS")
        self.assertIsNone(r["comparison"]["hajduch_error_pct"])
        self.assertEqual(
            [p["observed_limit"] for p in r["comparison"]["points"]], ["lower", "upper"] * 2
        )
        for low, high in zip(
            r["comparison"]["points"][::2], r["comparison"]["points"][1::2], strict=True
        ):
            self.assertGreater(low["hajduch_minus_observed"], 0)
            self.assertLess(high["hajduch_minus_observed"], 0)
            self.assertIsNone(low["observed_se"])

    def test_normal_simulator_entry_checks_both_measurements(self):
        from simulator.evidence import evaluate

        for case, status in (
            ("solar-hydrogen-continuum-window", "PASS"),
            ("hydrogen-photoionization-cross-section", "GAP"),
        ):
            (report,) = evaluate(case=case)
            self.assertEqual(report["status"], status)

    def test_curvature_to_force_and_excess_transport_work(self):
        from gravity.material_universality.charged_binding.hydrogen_continuum.records import (
            passive_transport,
        )
        from gravity.material_universality.charged_binding.hydrogen_continuum.transport import (
            local_slope_interval,
        )

        d = F(-1, 500000)
        # A quadratic with second derivative 20 attains one endpoint.
        self.assertEqual(local_slope_interval((3, 3), (d, d), 20), (3 + 10 * d, 3 - 10 * d))
        response = passive_transport((F(-2), F(3)))
        self.assertTrue(-3e-8 < response[0] < -2e-8)
        self.assertTrue(4e-8 < response[1] < 5e-8)
        with self.assertRaises(ValueError):
            local_slope_interval((0, 1), (d, 0), -1)

    def test_exact_coulomb_scaling_keeps_the_clock_ratio_while_changing_binding(self):
        from gravity.material_universality.charged_binding.hydrogen_continuum.transport import (
            coulomb_gaps,
        )

        binding, clock = coulomb_gaps(1, 1)
        self.assertEqual(binding / clock, F(36, 35))
        for lapse, strength in [(F(10, 11), 1), (F(2, 3), F(4, 3))]:
            free, bound = coulomb_gaps(lapse, strength)
            self.assertEqual(free / binding, lapse * strength**2)
            self.assertEqual(free / bound, binding / clock)

    def test_short_wavelength_excess_after_independent_amplitude_calibration(self):
        from gravity.material_universality.charged_binding.hydrogen_continuum.records import (
            lab_controls,
        )

        r = lab_controls()
        self.assertAlmostEqual(r["observed_712_over_910"], 3.93 / 6.25)
        self.assertLess(r["predicted_712_over_910"], 0.53)
        lo, hi = r["compatible_common_gain"]
        self.assertTrue(1.01 < lo < 1.02)
        self.assertGreater(hi, 1.05)
        self.assertEqual(r["interior_regional_misses_A"], [798, 712, 660, 649, 636, 623])
