"""Observable-level checks on same-night ranging and recovery of a spin resonance."""

import unittest
from math import exp


class ThermalTests(unittest.TestCase):
    def test_cooling_map_composes_and_preserves_equilibrium(self):
        from quantum.energy_exchange.simultaneous_drives.temperature.model import cool

        self.assertAlmostEqual(
            cool(cool(3.0, 1.0, 2.0, 0.4), 1.0, 2.0, 0.6), cool(3.0, 1.0, 2.0, 1.0)
        )
        self.assertAlmostEqual(cool(1.0, 1.0, 2.0, 1.0), 1.0)
        self.assertAlmostEqual(cool(3.0, 1.0, 2.0, 1.0), 1 + 2 * exp(-0.5))


class MatchedDriveTests(unittest.TestCase):
    def test_equal_density_ensembles_have_different_conditional_path_lengths(self):
        from fractions import Fraction as F

        from quantum.energy_exchange.simultaneous_drives.temperature.witness import (
            balanced_density,
            path_turns_squared,
        )

        x = ((1, 0, 0), (-1, 0, 0))
        z = ((0, 0, 1), (0, 0, -1))
        self.assertEqual(balanced_density(x), balanced_density(z))
        self.assertEqual(balanced_density(x), (F(0), F(0), F(0)))
        self.assertEqual([path_turns_squared(v) for v in x], [0, 0])
        self.assertEqual([path_turns_squared(v) for v in z], [1, 1])

    def test_cold_spectra_calibrate_each_amp_independently_of_warm_readout(self):
        from quantum.energy_exchange.simultaneous_drives.temperature import model

        therm = ([50, 100, 150, 200], [0, 100, 170, 160])
        self.assertAlmostEqual(model.connected_heating(therm, 50)[0], 75)
        self.assertTrue(model.connected_heating(therm, -2)[1])


class InertiaTests(unittest.TestCase):
    def test_isotropic_fourth_moment_leaves_absolute_inertia_free(self):
        from fractions import Fraction as F

        from gravity.orbits.lunar_echo.rotation.source import (
            shell_monomial,
            spin_acceleration,
        )

        self.assertEqual(shell_monomial((0, 0, 0)), 1)
        self.assertEqual(shell_monomial((2, 0, 0)), F(1, 3))
        self.assertEqual(shell_monomial((4, 0, 0)), F(1, 5))
        self.assertEqual(shell_monomial((2, 2, 0)), F(1, 15))
        self.assertEqual(shell_monomial((1, 1, 1)), 0)
        self.assertEqual(spin_acceleration(2) / spin_acceleration(1), F(5, 11))


class ArchiveTests(unittest.TestCase):
    def test_corrected_apache_point_range_and_station_error_are_distinct(self):
        import csv
        import json

        from gravity.orbits.lunar_echo.rotation import archive

        rows = archive.observations()
        sources = json.loads((archive.HERE / "data/archives.json").read_text())
        self.assertEqual(len(rows), 691)
        self.assertEqual(sources["nasa_new_np_error_in_comment"], len(rows))
        self.assertEqual(len(sources["retimed_same_session"]), 2)
        with (archive.HERE / "data/observations.csv").open() as f:
            raw = next(csv.DictReader(f))
        self.assertGreater(float(raw["shot_bin_rms_ps"]), float(raw["error_ps"]))
        self.assertEqual(len({(p.utc, p.target) for p in rows}), len(rows))

    def test_fresh_range_forecast_retains_signed_errors_for_both_models(self):
        from simulator.evidence import evaluate

        (a,) = evaluate(case="lunar-rigid-rotation")
        self.assertEqual((a["status"], a["standard"]["status"]), ("GAP", "PASS"))
        self.assertEqual(len(a["comparison"]["points"]), 358)
        self.assertEqual(a["contrast"]["rigid_s"]["nights"], 80)
        self.assertGreater(a["contrast"]["rigid_rotation_on_de421_s"]["rms_m"], 15)
        self.assertLess(a["contrast"]["de421_rotation_on_rigid_s"]["rms_m"], 0.5)
        self.assertLess(
            a["model_difference_contrast_rms_m"]["refined_same_state_s"], 0.002
        )

    def test_temperature_and_cooling_holdouts(self):
        from simulator.evidence import evaluate

        (a,) = evaluate(case="spin-thermal-transfer")
        (b,) = evaluate(case="spin-pulse-recovery")
        self.assertEqual((a["status"], b["status"]), ("GAP", "PASS"))
        self.assertEqual(len(a["comparison"]["points"]), 120)
        self.assertEqual(len(b["comparison"]["points"]), 10)
        self.assertGreater(
            a["by_spin_and_temperature"]["Q1-150"]["largest_predicted_kHz"], 0
        )
        self.assertLess(
            a["by_spin_and_temperature"]["Q1-150"]["largest_observed_kHz"], 0
        )
