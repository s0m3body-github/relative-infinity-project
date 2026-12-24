"""Independent photon calibration and a quadratic energy recipient."""

import math
from fractions import Fraction as F
from unittest import TestCase

from cosmology.expansion_rate.acoustic.recombination.supplies import (
    oscillator,
    photons,
    records,
)


class ElectronSupplyTests(TestCase):
    def test_six_equal_phase_bits_suffice_for_one_clock_error_and_five_can_fail(self):
        trial = records.oscillator_trial()
        c = trial["central"]
        peak = F(str(c["clock_abs_ceiling_yr"]))
        amplitude = F(str(c["hydrogen_hi_ppm"])) / 10**6
        goal = F("3.4e-17")
        lower, _ = oscillator.phase_cell_error(peak, amplitude, 32)
        _, upper = oscillator.phase_cell_error(peak, amplitude, 64)
        self.assertGreater(lower, goal)
        self.assertLess(upper, goal)
        _, wide = oscillator.phase_cell_error(
            peak + F("1.96") * F(str(trial["external_errors"]["clock_abs_ceiling_yr"])),
            amplitude
            + F("1.96e-6") * F(str(trial["external_errors"]["hydrogen_hi_ppm"])),
            64,
        )
        self.assertLess(wide, goal)

    def test_one_more_electron_and_photon_give_identical_mixed_work(self):
        # A mode of empty energy 3 has energy 5 at one electron.
        self.assertEqual(photons.mixed_work(9, 16, 0), (2, 2))
        lo, hi = photons.mixed_work(9, 16, 1)
        self.assertGreater(lo, 0)
        self.assertLess(hi, 2)
        self.assertEqual(photons.mixed_work("1e-80", 0, 0), (0, 0))
        lo, hi = photons.mixed_work("9e-80", "16e-80", 0)
        self.assertLessEqual(lo, F("2e-40"))
        self.assertGreaterEqual(hi, F("2e-40"))

    def test_finite_planck_reading_and_measured_temperature_law(self):
        lo, hi = photons.planck_moment(128)
        self.assertLess(float(lo), math.pi**2 / 6)
        self.assertGreater(float(hi), math.pi**2 / 6)
        self.assertLess(hi - lo, F(1, 16000))
        lo, hi = photons.thermal_energy(300)
        self.assertLess(2390, float(lo / photons.H_EV_S))
        self.assertLess(float(hi / photons.H_EV_S), 2450)
        self.assertEqual(photons.thermal_energy(600), (4 * lo, 4 * hi))

    def test_working_field_conserves_contact_energy_and_expansion_work(self):
        parameters = oscillator.Model(60.0, 4.0, 0.30, 0.00008, 0.00002)
        pts = oscillator.trajectory(
            parameters, 0.15, 0.001, 1.0, intervals=256, phase_step=0.12
        )
        self.assertLess(pts["ledger_error"], 2e-13)
        self.assertGreater(pts["final_field"], 0)
        self.assertLess(abs(pts["x"][-1]), 0.01)

    def test_free_matter_solution_exposes_the_period_abundance_degeneracy(self):
        for k in (50.0, 500.0):
            low, high = oscillator.dust_abundance_interval(0.32, k)
            self.assertLess(low, 3 * 0.32**2 / 8)
            self.assertGreater(high, 3 * 0.32**2 / 8)
            val = oscillator.dust_abundance(0.32, k)
            self.assertLessEqual(low, val)
            self.assertLessEqual(val, high)

    def test_temperature_and_two_photon_calibration_use_both_chopper_readings(self):
        from simulator.evidence import evaluate

        (r,) = evaluate(case="rubidium-thermal-photon-work")
        self.assertEqual((r["status"], r["standard"]["status"]), ("PASS", "PASS"))
        p = r["comparison"]["points"]
        self.assertEqual([x["observed"] for x in p], [1400, -48])
        self.assertTrue(1100 < p[0]["hajduch"] < 1250)
        self.assertEqual(p[1]["hajduch"], 0)
        self.assertGreater(
            records.cosmic_test()["minimum_strength_at_central_target"], 1e13
        )

    def test_spectral_payment_requires_a_middle_band_under_the_stated_controls(self):
        trial = records.cosmic_test()
        self.assertGreater(trial["minimum_share_between_2p8_and_6_eV"], 0.83)
        self.assertAlmostEqual(
            sum(
                trial[k]
                for k in (
                    "upper_share_below_2p8_eV",
                    "upper_share_above_6_eV",
                    "minimum_share_between_2p8_and_6_eV",
                )
            ),
            1.0,
        )
        self.assertLess(trial["lab_upper_cosmic_eV_for_T2"], 6e-9)

    def test_measured_hydrogen_and_clock_use_the_same_unadjusted_galaxy_fit(self):
        from simulator.evidence import evaluate

        (hydrogen,) = evaluate(case="quasar-hydrogen-electron-oscillator")
        (clock,) = evaluate(case="ytterbium-drift-electron-oscillator")
        self.assertEqual(hydrogen["status"], "PASS")
        self.assertEqual(clock["status"], "GAP")
        self.assertEqual(
            (hydrogen["standard"]["status"], clock["standard"]["status"]),
            ("PASS", "PASS"),
        )
        self.assertEqual(hydrogen["benchmark"], clock["benchmark"])
        h = hydrogen["comparison"]["points"][0]
        self.assertEqual(h["observed"], -9.5)
        self.assertLess(abs(h["hajduch"]), 0.03)
        self.assertLess(hydrogen["metrics"]["largest_endpoint_residual_se"], 1.3)
        c = clock["comparison"]["points"][0]
        self.assertLess(c["hajduch_minus_observed"] / c["observed_se"], -12)
        self.assertTrue(0.09 < clock["phase_angle_share_at_nominal_density"] < 0.10)
        self.assertLess(clock["hubble_displacements_drift_per_yr"][0], 0)
        self.assertGreater(clock["hubble_displacements_drift_per_yr"][1], 0)

    def test_returned_electron_work_and_field_pressure_account_for_the_recipient(self):
        trial = records.oscillator_trial()["central"]
        self.assertTrue(0.001 < trial["electron_work_share_of_present_field"] < 0.002)
        self.assertLess(trial["pressure_work_by_field_crit"], 0.0)
        self.assertAlmostEqual(
            trial["field_comoving_at_visibility_crit"]
            + trial["electron_work_since_visibility_crit"]
            - trial["pressure_work_by_field_crit"],
            trial["present_field_crit"],
            12,
        )

    def test_external_distance_inputs_permit_opposite_clock_drifts_inside_the_measured_band(
        self,
    ):
        from json import loads
        from pathlib import Path

        profile = loads(
            Path(records.__file__).with_name("phase-profile.json").read_text()
        )
        drifts = [r["clock_drift_yr"] * 1e17 for r in profile["H0_profile"]]
        admitted = [x for x in drifts if abs(x + 3.1) < 1.96 * 3.4]
        self.assertLess(min(admitted), 0)
        self.assertGreater(max(admitted), 0)
        self.assertGreater((max(drifts) - min(drifts)) / 2, 13 * 3.4)
        for key in ("omega_phi_h2", "hydrogen_ppm", "clock_drift_yr"):
            fine = profile["fine_grid"][key]
            self.assertLess(
                abs(profile["direct_ode_at_fine_calibration"][key] / fine - 1), 0.0001
            )
