"""Physical counterexamples and calibration boundaries for the two neighborhood tests."""

from dataclasses import replace
from fractions import Fraction
from math import isclose
from unittest import TestCase
from unittest.mock import patch

from gravity.quantum_exchange import bridge
from gravity.tungsten_phase.curvature import gravity
from quantum.energy_exchange.simultaneous_drives import phases


class ThreeCloudTests(TestCase):
    def setUp(self):
        self.pulses = gravity.Pulses(lower_apex=0.3, spacing=0.25)
        self.heights = [i / 100 for i in range(101)]

    def test_constant_and_linear_fields_cancel_in_the_difference(self):
        field = gravity.Profile(self.heights, [1e-6 * (2 - z) for z in self.heights])
        for read in (gravity.potential_phase, gravity.force_phase):
            low, high = gravity.adjacent_phases(field, self.pulses, read)
            expected = -1e-6 * self.pulses.spacing * gravity.K * self.pulses.period**2
            self.assertAlmostEqual(low, expected, places=9)
            self.assertAlmostEqual(high, expected, places=9)

    def test_equal_central_field_and_gradient_allow_a_distinct_tide_record(self):
        knots = [(i + 0.5) / 100 for i in range(100)]
        field = gravity.Profile(
            knots, [1e-6 * ((z - 0.55) ** 2 - 0.005**2) for z in knots]
        )
        for z in (0.548, 0.55, 0.552):
            self.assertAlmostEqual(field.acceleration(z), 0, places=19)
        expected = 2e-6 * self.pulses.spacing**2 * gravity.K * self.pulses.period**2
        for read in (gravity.potential_phase, gravity.force_phase):
            low, high = gravity.adjacent_phases(field, self.pulses, read)
            self.assertAlmostEqual(high - low, expected, places=9)
            a, b = gravity.adjacent_phases(field, replace(self.pulses, spacing=0), read)
            self.assertEqual((a, b), (0, 0))

    def test_source_response_enters_the_hajduch_matter_action(self):
        field = gravity.Profile(self.heights, [1e-6 for _ in self.heights])
        with patch.object(bridge, "source_mass", return_value=0):
            self.assertEqual(gravity.potential_phase(field, 0.4, self.pulses), 0)
            self.assertGreater(gravity.force_phase(field, 0.4, self.pulses), 0)

    def test_field_extrapolation_is_detectable(self):
        field = gravity.Profile([0, 1], [1, 2])
        self.assertAlmostEqual(field.primitive(0.5), 0.625)
        with self.assertRaises(ValueError):
            field.acceleration(-0.001)
        with self.assertRaises(ValueError):
            field.primitive(1.001)

    def test_solved_source_heights_are_exchangeable_and_require_active_mass(self):
        from gravity.tungsten_phase.curvature import source

        heights = (0.50, 0.72)
        p = gravity.Pulses(lower_apex=0.15)
        first = source.source_adjacent(heights, p, "potential", panels=4)
        swapped = source.source_adjacent(heights[::-1], p, "potential", panels=4)
        self.assertEqual(first, swapped)
        reference = source.source_adjacent(heights, p, "force", panels=4)
        self.assertLess(max(abs(a - b) for a, b in zip(first, reference)), 2e-6)
        # With height upward the plotted terrestrial g decreases. A source
        # below the probe therefore contributes a positive downward acceleration.
        columns = source.newtonian.cylinder_columns(1.0, 3)
        self.assertGreater(source.layer_field(0.5, columns, source.a.NOMINAL), 0)
        with patch.object(bridge, "source_mass", return_value=0):
            self.assertEqual(
                source.source_adjacent(heights, p, "potential", panels=2), (0, 0)
            )

    def test_cloud_bands_are_withheld_from_the_geometry_calibration(self):
        from gravity.tungsten_phase.curvature import source

        field, _ = gravity.published_inputs()
        bands = source.cloud_bands()
        changed = gravity.Profile(
            field.z,
            [
                v + int(any(l <= z <= h for l, h in bands))
                for z, v in zip(field.z, field.a)
            ],
        )
        self.assertEqual(source.training_fields(field), source.training_fields(changed))
        heights = source.fit_layers(source.training_fields(field))
        self.assertTrue(0.500 < heights[0] < 0.503)
        self.assertTrue(0.693 < heights[1] < 0.696)


class SimultaneousDriveTests(TestCase):
    def test_two_diagonal_drives_and_one_shared_slot(self):
        self.assertAlmostEqual(phases.local_phase(-0.03, 0.12), 0.09)
        self.assertAlmostEqual(phases.equal_slots(-0.03, 0.12), 0.045)
        self.assertEqual(phases.mixed_phase(0.0, 0.2, 0.03), 0)
        self.assertAlmostEqual(phases.mixed_phase(0.30, 0.30, -0.003), -0.003)

    def test_calibration_uses_only_single_drives_and_shares_their_errors(self):
        singles, joint = phases.load_data()
        forecast = phases.forecast(singles, joint)
        self.assertEqual([len(singles[k]) for k in ("Q2", "Q4")], [8, 10])
        self.assertEqual(len(forecast.predictions), 7)
        changed = [replace(row, phase=row.phase + 1) for row in joint]
        self.assertEqual(forecast, phases.forecast(singles, changed))
        self.assertGreater(forecast.covariance[2][3], 0)
        self.assertTrue(isclose(forecast.predictions[1], 0.005313538459681411))
        self.assertTrue(
            isclose(forecast.covariance[1][1] ** 0.5, 0.0017354989393463094)
        )

    def test_signed_phase_reversal_and_power_interpolation(self):
        singles, joint = phases.load_data()
        reversed_singles = {
            key: [replace(r, phase=-r.phase) for r in rows]
            for key, rows in singles.items()
        }
        signed = phases.forecast(singles, joint)
        reverse = phases.forecast(reversed_singles, joint)
        for a, b in zip(signed.predictions, reverse.predictions, strict=True):
            self.assertAlmostEqual(a, -b)
        self.assertEqual(signed.covariance, reverse.covariance)

    def test_power_law_calibration_recovers_a_signed_exact_control(self):
        rows = [phases.Datum(a, -0.75 * a**1.8, 0.001) for a in (0.05, 0.1, 0.2, 0.3)]
        fit = phases.power_law(rows)
        self.assertAlmostEqual(fit.coefficient, -0.75, places=8)
        self.assertAlmostEqual(fit.exponent, 1.8, places=8)

    def test_low_drive_forecast_never_uses_the_high_outcomes_to_fit(self):
        singles, joint = phases.load_data()
        prediction = phases.forecast(singles, joint)
        shape = [phases.mixed_phase(d.amplitude, d.amplitude, 1) for d in joint]
        residual = [r.phase - p for r, p in zip(joint, prediction.predictions)]

        def heldout(errors):
            return phases.forecast_high(
                errors, prediction.covariance, shape, (1, 2, 3), (4, 5, 6)
            )

        base = heldout(residual)
        changed = heldout(residual[:4] + [10, 20, 30])
        self.assertEqual(
            base["high_predicted_excess_rad"], changed["high_predicted_excess_rad"]
        )
        self.assertGreater(changed["high_chi2"], base["high_chi2"])

    def test_exact_common_error_witness_and_equal_slot_obstruction(self):
        singles, joint = phases.load_data(Fraction)
        controls = singles["Q2"] + singles["Q4"]
        lower, upper, shifts = phases.shared_error_witness(Fraction(1))
        self.assertTrue(Fraction(2) < lower <= upper < Fraction(2371, 1000))
        for i, d in enumerate(joint):
            w = [
                v
                for k in ("Q2", "Q4")
                for v in phases.interpolation(singles[k], d.amplitude, 2)
            ]
            self.assertEqual(
                sum(
                    a * (c.phase + c.error * b) for a, c, b in zip(w, controls, shifts)
                ),
                d.phase + d.error * shifts[len(controls) + i],
            )
        self.assertGreater(
            phases.shared_error_witness(Fraction(1, 2))[0], Fraction("60.36")
        )

    def test_paired_cases_preserve_adverse_results_and_error_assumptions(self):
        from simulator.evidence import evaluate

        (cloud,) = evaluate(case="three-cloud-gravity-phase")
        (spin,) = evaluate(case="simultaneous-qubit-phase")
        for report in (cloud, spin):
            self.assertEqual(
                (report["status"], report["standard"]["status"]), ("GAP", "GAP")
            )
        self.assertLess(
            cloud["comparison"]["points"][0]["hajduch_minus_observed"], -0.005
        )
        lo, hi = spin["marginal_95_sensitivity"]["simultaneous_fraction_of_additive"]
        self.assertTrue(0.5 < lo < 1 < hi)
