import math
import unittest

from gravity.compact_binary.strong_fall.moving_shell.stress.spectra.inclination import (
    orbit,
)


class InclinationControls(unittest.TestCase):
    def test_mass_function_predicts_two_tilts_with_one_velocity_ratio(self):
        for mass, degrees in ((0.172, 40.20), (0.15510, 41.92)):
            i = orbit.tilt(mass)
            self.assertAlmostEqual(math.degrees(i), degrees, delta=0.015)
            self.assertAlmostEqual(
                mass * math.sin(i) ** 3 / (1 + orbit.RATIO) ** 2, orbit.MASS_FUNCTION
            )
            self.assertGreater(orbit.tilt(mass, orbit.RATIO + 0.13), i)

    def test_finite_harmonics_enclose_clock_at_every_test_phase(self):
        for mass in (0.172, 0.15510):
            radius, z = orbit.parameters(mass)
            for k in (3, 5, 12):
                for b in range(129):
                    phi = 2 * math.pi * b / 128
                    s = 2 * z / (1 + z * z)
                    exact = -2 * radius * math.log1p(-s * math.sin(phi))
                    finite = 2 * radius * math.log1p(z * z) + orbit.series(
                        radius, z, phi, 1, k
                    )
                    self.assertLessEqual(
                        abs(exact - finite), orbit.tail(radius, z, k) + 1e-10
                    )
            self.assertLess(orbit.tail(radius, z, 12), 0.002)

    def test_two_low_harmonics_are_absorbed_by_ell1_with_the_correct_sign(self):
        r, z = orbit.parameters(0.172)
        x_ns = orbit.AXIS * 1e9
        dx, deta = orbit.absorbed(r, z)
        for b in range(40):
            phi = 2 * math.pi * b / 40
            roemer = dx * math.sin(phi) - x_ns * deta * math.cos(2 * phi) / 2
            self.assertAlmostEqual(orbit.series(r, z, phi, 1, 2), roemer)
        self.assertGreater(dx, 1000)
        self.assertGreater(deta, 3e-6)

    def test_polarization_slope_can_stay_fixed_at_either_tilt(self):
        for mass in (0.15510, 0.172):
            zeta = orbit.tilt(mass)
            alpha = orbit.magnetic_angle(zeta, -8.45)
            self.assertAlmostEqual(math.sin(alpha) / math.sin(zeta - alpha), -8.45)
            self.assertGreater(alpha, zeta)

    def test_shared_weak_clock_readout_keeps_light_mass_as_a_sensitivity(self):
        from simulator.evidence import evaluate

        (r,) = evaluate(case="j0348-shapiro-inclination")
        self.assertEqual((r["status"], r["standard"]["status"]), ("PASS", "PASS"))
        self.assertLess(r["metrics"]["nominal"] - 69, -25)
        self.assertGreater(r["mass_alternative"]["h3_ns"], r["metrics"]["nominal"])
        self.assertLess(r["mass_alternative"]["h3_ns"] - r["metrics"]["nominal"], 2)

    def test_parkes_axis_transfer_records_the_signed_gap_under_both_conventions(self):
        from simulator.evidence import evaluate

        (r,) = evaluate(case="j0348-parkes-projected-axis")
        self.assertEqual((r["status"], r["standard"]["status"]), ("GAP", "GAP"))
        self.assertAlmostEqual(r["measured_difference_us"], 8.62)
        self.assertLess(r["signed_residual_us"], -7.3)
        self.assertGreater(r["empirical_drift_control"]["minimum_gap_us"], 1.0)

    def test_observed_polarization_reverses_the_preference_across_emission_models(self):
        import json
        from pathlib import Path

        study = Path(orbit.__file__).parent
        r = json.loads((study / "results" / "polarization.json").read_text())
        self.assertEqual(len(r["frequencies_MHz"]), 8)
        self.assertEqual(r["effelsberg"][0]["dof"], 28)
        a, b = r["meerkat"]
        self.assertGreater(b["chi2"] - a["chi2"], 4)
        a, b = r["separate_component_angles"]
        self.assertLess(b["chi2"] - a["chi2"], -2)

    def test_separate_arrivals_and_all_phase_bound(self):
        import json
        from pathlib import Path

        results = Path(orbit.__file__).parent / "results"
        t = json.loads((results / "timing.json").read_text())
        self.assertEqual(
            t["phase_counts"], {"Arecibo": 7773, "GBT": 169, "Effelsberg": 179}
        )
        self.assertLess(
            t["all"]["fixed_mass_separation_sigma"],
            t["any_phases_diagonal_separation_upper_sigma"],
        )
        self.assertLess(t["any_phases_diagonal_separation_upper_sigma"], 0.09)
        a = json.loads((results / "molonglo.json").read_text())
        self.assertEqual(a["early"]["n"], 41)
        self.assertEqual(a["early"]["free_no_shapiro"], a["late"]["free_no_shapiro"])
        self.assertLess(a["early"]["separation_sigma"], 0.0002)
