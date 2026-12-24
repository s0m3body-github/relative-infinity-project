"""Finite light paths, their acoustic scale and the sign of a calibrated loss."""

from fractions import Fraction as F
from unittest import TestCase

from cosmology.expansion_rate.acoustic import distances, plasma, records


class AcousticDistanceTests(TestCase):
    def test_passive_contacts_and_calibration(self):
        self.assertEqual(distances.relative_flux(F(3, 5), F(3, 5)), 1)
        self.assertEqual(distances.relative_flux(F(3, 5), F(3, 5) * F(7, 8)), F(7, 8))
        # A more obscured calibrator reverses the sign.
        self.assertEqual(distances.relative_flux(F(1, 2), F(3, 4)), F(3, 2))
        self.assertGreater(distances.required_flux("73.50", "67.19"), 1)

    def test_finite_integral_contains_independent_exact_solutions(self):
        z = F(5, 4)
        for matter, expected in ((0, z), (1, F(2, 3))):
            low, high = distances.integral_bounds(z, matter, 128)
            self.assertLessEqual(low, expected)
            self.assertGreaterEqual(high, expected)
            self.assertLess(high - low, F(1, 10000))

    def test_one_product_controls_all_three_distances(self):
        for kind in ("DV", "DM", "DH"):
            first = distances.distance(0.7, kind, 67, 0.3, 150)
            second = distances.distance(0.7, kind, 75, 0.3, 134)
            self.assertAlmostEqual(first, second, places=12)

    def test_one_uncertain_scale_correlates_every_distance(self):
        jacobian = [[2.0, -3.0], [4.0, 1.0]]
        covariance = [[1.0, 0.0], [0.0, 0.0]]
        self.assertEqual(
            distances.propagate(jacobian, covariance), [[4.0, 8.0], [8.0, 16.0]]
        )

    def test_release_order_and_covariance_are_preserved(self):
        rows, cov = distances.observations()
        self.assertEqual(len(rows), len(cov))
        self.assertEqual(
            [(r.z, r.kind) for r in rows[-2:]], [(2.33, "DH"), (2.33, "DM")]
        )
        self.assertNotEqual(cov[-1][-2], 0)

    def test_scale_fit_recovers_synthetic_ruler_with_correlated_data(self):
        rows = [
            distances.Observation(z, kind, distances.distance(z, kind, 70, 0.31, 143))
            for z, kind in ((0.5, "DM"), (0.5, "DH"), (1.0, "DV"))
        ]
        cov = [[0.1, -0.02, 0.0], [-0.02, 0.2, 0.0], [0.0, 0.0, 0.05]]
        fit = records.fit_scale(rows, cov, 70, 0.31)
        self.assertAlmostEqual(fit["ruler_Mpc"], 143, places=11)
        self.assertLess(fit["shape_chi_squared"], 1e-20)
        self.assertGreater(fit["bao_error_Mpc"], 0)

    def test_microwave_covariance_and_certified_acoustic_volume(self):
        means, cov = distances.calibration()
        self.assertEqual(round(means[0], 2), 67.19)
        self.assertLess(cov[0][1], 0)
        self.assertGreater(cov[0][2], 0)
        for kind in ("DM", "DH", "DV"):
            low, high = distances.distance_bounds("0.295", kind, *map(str, means))
            approx = distances.distance(0.295, kind, *means)
            self.assertLessEqual(float(low) - 1e-13, approx)
            self.assertGreaterEqual(float(high) + 1e-13, approx)

    def test_comoving_sound_and_diffusion_count_different_powers_of_time(self):
        steps = [(F(2), F(1, 2), F(1, 3)), (F(3), F(1, 4), F(3, 5))]
        k = F(9, 10)
        sound, variance = plasma.propagate(steps)
        self.assertEqual((sound, variance), (F(7, 4), F(37, 15)))
        faster = [(dt * k, speed, diffusion) for dt, speed, diffusion in steps]
        self.assertEqual(plasma.propagate(faster), (k * sound, k * variance))
        shorter_paths = [(dt, speed, diffusion * k) for dt, speed, diffusion in faster]
        self.assertEqual(plasma.propagate(shorter_paths), (k * sound, k**2 * variance))
        low, high = plasma.damping_ratio_bounds("138.15", "147.00")
        self.assertLessEqual(low**2 * F("138.15"), 147)
        self.assertGreaterEqual(high**2 * F("138.15"), 147)

    def test_published_case_retains_both_signed_residuals_and_the_adverse_result(self):
        from simulator.evidence import evaluate

        (report,) = evaluate(case="desi-acoustic-ruler")
        self.assertEqual(
            (report["status"], report["standard"]["status"]), ("GAP", "PASS")
        )
        self.assertAlmostEqual(report["metrics"]["chi_squared"], 58.4071, places=3)
        self.assertAlmostEqual(
            report["standard"]["metrics"]["chi_squared"], 20.5647, places=3
        )
        points = report["comparison"]["points"]
        self.assertTrue(all(p["hajduch_minus_observed"] < 0 for p in points))
        self.assertTrue(any(p["standard_minus_observed"] > 0 for p in points))
        self.assertTrue(any(p["standard_minus_observed"] < 0 for p in points))
