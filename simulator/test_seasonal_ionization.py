"""Reproduce the two archives and distinguish a dated circular interval from separation work."""

import unittest
from fractions import Fraction as F
from math import hypot


class SeasonalIonization(unittest.TestCase):
    def test_two_colour_limit_cancels_an_arbitrary_coulomb_tail_at_each_epoch(self):
        from gravity.material_universality.charged_binding.seasonal_ionization.response import (
            two_level_limit,
        )

        for limit, tail in [(F(17, 3), 91), (F(31, 5), F(-7, 9))]:
            self.assertEqual(
                two_level_limit(limit - tail / F(400), limit - tail / F(576)), limit
            )
        self.assertEqual(two_level_limit(F(1, 20**3), F(1, 24**3)), F(-1, 21120))

    def test_hydrogen_clock_and_hyperfine_convention(self):
        from gravity.material_universality.charged_binding.seasonal_ionization.response import (
            clock_ratio,
        )

        values = (120, 35, 40, 4)
        self.assertEqual(clock_ratio(*values), F(161, 155))
        self.assertEqual(
            clock_ratio(*(F(17, 13) * x for x in values)), clock_ratio(*values)
        )
        self.assertEqual(clock_ratio(120, 35, 41, 4) - clock_ratio(*values), F(1, 155))

    def test_information_bound_with_free_origins_and_signed_slope(self):
        from gravity.material_universality.charged_binding.seasonal_ionization.response import (
            potential_information,
        )

        self.assertEqual(potential_information([0, 0, 2, 2], [1] * 4), 4)
        self.assertEqual(potential_information([1, 1, 1], [1, 2, 3]), 0)
        info = potential_information([0, 1, 2], [1, 2, 3])
        self.assertGreater(info, 0)
        self.assertLess(info, 6)
        self.assertEqual(info, potential_information([2, 1, 0], [1, 2, 3]))

    def test_existing_short_range_interaction_reaches_the_optical_but_misses_circular_states(
        self,
    ):
        from gravity.material_universality.charged_binding.seasonal_ionization.response import (
            circular_gain,
            optical_gains,
        )

        for n, lower in [(20, F(93, 100)), (24, F(96, 100))]:
            gains = optical_gains(n)
            self.assertEqual(len(gains), n - 1)
            self.assertTrue(all(lower < gain <= 1 for gain in gains))
            self.assertTrue(1 < optical_gains(n, min_ell=0)[0] < F(1023, 1000))
        self.assertTrue(0 < circular_gain(27) < F(1, 10**74))
        self.assertTrue(0 < circular_gain(29) < F(1, 10**82))

    def test_scan_recovery_and_precision_with_missing_dates(self):
        from gravity.material_universality.charged_binding.seasonal_ionization.records import (
            scan_analysis,
        )

        study = scan_analysis()
        self.assertEqual([g["count"] for g in study["groups"]], [84, 275, 166])
        for g, published in zip(study["groups"], [9.4, -2.617, 0.736], strict=True):
            self.assertAlmostEqual(g["weighted_khz"], published, delta=0.2)
        self.assertAlmostEqual(study["combined"]["reduced_chi2"], 1.9343, places=3)
        self.assertEqual(study["dated_threshold_scans"], 0)
        self.assertTrue(0.0043 < study["dispersion_beta_floor"] < 0.0046)
        self.assertGreater(study["dispersion_beta_floor"], study["formal_beta_floor"])

    def test_mit_calendar_reversals_and_shared_systematics(self):
        from gravity.material_universality.charged_binding.seasonal_ionization.records import (
            circular_analysis,
        )

        study = circular_analysis()
        self.assertEqual(study["records"], 11)
        self.assertEqual(
            study["dates"], ["2000-04-12", "2000-05-08", "2000-05-16", "2000-05-21"]
        )
        self.assertEqual(study["polarity_changes_khz"], [-12, -16])
        self.assertEqual(study["even_change_khz"], -14)
        self.assertAlmostEqual(study["even_se_khz"], hypot(33, 33, 26, 34) / 2)
        self.assertTrue(0 < study["u_span"] < 2e-10)
        self.assertTrue(0.08 < study["even_beta_se"] < 0.3)
        self.assertAlmostEqual(study["low_density"]["mean_offset_khz"], 306, delta=1)
        self.assertAlmostEqual(study["low_density"]["reduced_chi2"], 3.3, delta=0.1)

    def test_independent_external_ruler_and_shared_optical_centre(self):
        from gravity.material_universality.charged_binding.seasonal_ionization.records import (
            series_analysis,
        )

        study = series_analysis()
        self.assertAlmostEqual(study["observed_khz"][0], 177568.9)
        self.assertAlmostEqual(study["predicted_khz"][0], 177556.83887)
        self.assertEqual(study["observed_khz"][1], 2511705805.2)
        self.assertGreater(study["covariance_khz2"][0][1], 0)
        self.assertAlmostEqual(
            study["two_level_limit_khz"], 822025399534.8455, places=3
        )
        self.assertGreater(study["two_level_dispersion_se_khz"], 14)

    def test_two_shared_predictions_on_the_published_measurements(self):
        from simulator.evidence import evaluate

        for name in (
            "hydrogen-rydberg-series-spacing",
            "hydrogen-circular-ramsey-dates",
        ):
            (record,) = evaluate("ideal", name)
            self.assertEqual(len(record["comparison"]["points"]), 2)
            for point in record["comparison"]["points"]:
                self.assertAlmostEqual(point["hajduch_minus_standard"], 0, places=6)
                self.assertAlmostEqual(
                    point["standard_minus_observed"],
                    -point["observed"] + point["standard"],
                )

    def test_opposite_stark_slopes_eliminate_field_and_retain_a_material_shift(self):
        from gravity.material_universality.charged_binding.seasonal_ionization.response import (
            field_weights,
        )

        a, b = field_weights(-81, 75)
        self.assertEqual(a + b, 1)
        self.assertEqual(a * (-81) + b * 75, 0)
        for error in (F(-3, 5), F(7, 11)):
            self.assertEqual(a * (2 - 81 * error) + b * (2 + 75 * error), 2)
        self.assertTrue(F(93, 100) <= a * F(93, 100) + b * F(99, 100) <= 1)
        with self.assertRaises(ValueError):
            field_weights(4, 8)

    def test_measured_field_sweeps_and_blinded_frequency_origin(self):
        from gravity.material_universality.charged_binding.seasonal_ionization.records import (
            field_analysis,
            field_report,
        )

        d = field_analysis()
        self.assertEqual(d["sample_counts"], [172, 190, 206, 220])
        self.assertTrue(-82 < d["minus_slope_mhz_per_v_cm"] < -73)
        self.assertTrue(73 < d["plus_slope_mhz_per_v_cm"] < 82)
        self.assertEqual(d["shared_anchor_variance_khz2"], 441)
        self.assertEqual(
            [p["observed"] for p in field_report()["comparison"]["points"]],
            [21, -20, 0],
        )

    def test_exact_parabolic_stark_branches_and_radial_perturbation(self):
        from gravity.material_universality.charged_binding.seasonal_ionization.response import (
            parabolic_state,
            stark_link_squared,
        )
        from gravity.quantum_exchange.hydrogen_source.atom import radial_square

        for n in (4, 20, 24):
            for ell in (2, n - 1):
                matrix2 = radial_square((n, ell), (n, ell - 1), 1) * F(
                    ell * ell - 1, 4 * ell * ell - 1
                )
                self.assertEqual(
                    stark_link_squared(n, ell, 1) * F(3 * n, 2) ** 2, matrix2
                )
            for k in (0, 2):
                w, dipole = parabolic_state(n, k, 1)
                self.assertEqual(sum(w), 1)
                self.assertEqual(dipole, k)
                self.assertTrue(all(v >= 0 for v in w))
                self.assertEqual((w, -dipole), parabolic_state(n, -k, 1))
        with self.assertRaises(ValueError):
            parabolic_state(20, 1, 1)
