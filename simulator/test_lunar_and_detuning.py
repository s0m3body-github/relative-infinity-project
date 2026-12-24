"""Conservation, sign, holdout and clock-record checks for the two forecasts."""

import unittest
from dataclasses import replace
from fractions import Fraction


class DetuningTests(unittest.TestCase):
    def test_virtual_exchange_is_odd_and_approaches_the_dispersive_limit(self):
        from quantum.energy_exchange.simultaneous_drives.detuning import phase

        for sign in (-1, 1):
            delta = 100 * sign
            shift = phase.virtual_shift(delta, 1)
            self.assertAlmostEqual(shift * (delta + shift), 1)
            self.assertLess(abs(shift - 1 / delta), 1.1e-6)
            self.assertEqual(shift, -phase.virtual_shift(-delta, 1))

    def test_pairing_preserves_linear_phase_and_shared_offset(self):
        from quantum.energy_exchange.simultaneous_drives.detuning import phase

        scan = [(x, 0.125 - 2 * x) for x in (-0.07, -0.04, 0.03, 0.06)]
        odd, even = phase.pair(scan, 0, 0.05)
        self.assertAlmostEqual(odd, -0.1)
        self.assertAlmostEqual(even, 0.125)
        with self.assertRaises(ValueError):
            phase.pair(scan, 0, 0.08)

    def test_microwave_frequency_calibration_uses_only_training_amplitudes(self):
        from quantum.energy_exchange.simultaneous_drives.detuning import phase

        scans = phase.read_scans()["Q4"]
        controls, held = phase.partition(scans)
        self.assertEqual((len(controls), len(held)), (4, 3))
        fit = phase.calibrate(controls)
        modified = {
            a: [(f, p + 1) for f, p in track] if a in held else track
            for a, track in scans.items()
        }
        self.assertEqual(fit, phase.calibrate(phase.partition(modified)[0]))

    def test_signed_phase_transfers_across_detuning_and_even_gain_fails_on_second_spin(
        self,
    ):
        from simulator.evidence import evaluate

        (r,) = evaluate(case="spin-detuning-reversal")
        self.assertEqual((r["status"], r["standard"]["status"]), ("PASS", "PASS"))
        self.assertEqual(r["published_phase_counts"], {"Q3": 456, "Q4": 555})
        self.assertEqual(len(r["sweeps"]), 6)
        self.assertEqual(sum(p["observed"] > 0 for p in r["comparison"]["points"]), 40)
        transfer = r["Q3_to_Q4_even_phase"]
        high = transfer["Q3_power_scaled"]["heldout_sweeps"][-1]
        self.assertLess(high["observed_rad"], 0)
        self.assertGreater(high["predicted_rad"], 0)
        self.assertLess(
            transfer["Q4_local"]["rms_rad"], transfer["constant"]["rms_rad"]
        )
        self.assertLess(
            transfer["constant"]["rms_rad"], transfer["Q3_power_scaled"]["rms_rad"]
        )


class LunarTests(unittest.TestCase):
    def test_station_clock_units_and_corrected_release(self):
        from gravity.orbits.lunar_echo import normal_points as np

        rows = np.read()
        self.assertEqual(len(rows), 4296)
        self.assertEqual(
            (rows[0].utc, rows[0].target), ("2006-04-07T06:26:30.0000000", 3)
        )
        self.assertEqual(rows[0].time_s, Fraction("2.6494326499837"))
        self.assertEqual(rows[0].error_ps, Fraction("53.8"))
        self.assertEqual(np.systematic_ps("2012-04-07T07:44:05.0000000"), 60)
        self.assertEqual(np.systematic_ps("2012-04-06T06:29:35.0000000"), 23)
        self.assertEqual(sum(r.utc >= np.SPLIT for r in rows), 620)

    def test_positive_sources_with_equal_mass_dipole_and_quadrupole_have_different_fields(
        self,
    ):
        # Distances in a, masses in m, accelerations in Gm/a². Both clouds are centered at zero.
        cloud = [(Fraction(1), 2), (Fraction(-2), 1)]
        mirror = [(-z, m) for z, m in cloud]

        def moments(s):
            return [sum(m * z**k for z, m in s) for k in range(4)]

        self.assertEqual(moments(cloud), [3, 0, 6, -6])
        self.assertEqual(moments(mirror), [3, 0, 6, 6])

        def acceleration(s):
            return sum(-m / (4 - z) ** 2 for z, m in s)

        self.assertEqual(acceleration(cloud), Fraction(-1, 4))
        self.assertEqual(acceleration(mirror), Fraction(-33, 100))

    def test_holdout_and_reduced_force_gap_survive_replay(self):
        from simulator.evidence import evaluate

        (forecast,) = evaluate(case="lunar-echo-forecast")
        (reduced,) = evaluate(case="lunar-echo-quadrupole")
        for record in (forecast, reduced):
            self.assertEqual(
                (record["status"], record["standard"]["status"]), ("GAP", "GAP")
            )
            self.assertEqual(record["training_count"], 3676)
            self.assertEqual(len(record["comparison"]["points"]), 620)
            self.assertEqual(record["bracketed_by_apollo15"]["propagated"]["n"], 298)
            self.assertTrue(
                all(
                    p["hajduch_minus_standard"] == 0
                    for p in record["comparison"]["points"]
                )
            )
        rms = forecast["force_and_integration_sensitivity"]
        self.assertLess(rms["moon_shape_s"]["rms_m"], 0.4)
        self.assertGreater(rms["earth_shape_s"]["rms_m"], 10)
        self.assertLess(forecast["metrics"]["rms_m"], 0.09)

    def test_two_body_positions_recoil_about_the_same_center(self):
        from gravity.orbits.lunar_echo.normal_points import split_relative

        earth, moon = split_relative(20, 9, 8, 1)
        self.assertEqual((earth, moon), (19, 28))
        self.assertEqual((8 * earth + moon) / 9, 20)

    def test_reflector_contrast_removes_a_common_linear_clock_drift(self):
        from gravity.orbits.lunar_echo import normal_points as np

        rows = np.read()
        a = replace(rows[0], utc="2020-06-02T05:10:00.0000000", target=3)
        b = replace(a, utc="2020-06-02T05:12:00.0000000", target=0)
        c = replace(a, utc="2020-06-02T05:15:00.0000000")
        d = replace(b, utc="2020-06-02T05:16:00.0000000")
        contrasts = np.bracketed([a, b, c, d], [4, 10, 19, 22])
        self.assertEqual(len(contrasts), 1)
        self.assertAlmostEqual(contrasts[0][1], 0)

    def test_differential_uncertainty_can_share_an_anchor(self):
        from gravity.orbits.lunar_echo import normal_points as np

        a = replace(np.read()[0], utc="2020-06-02T05:10:00.0000000", target=3)
        b = replace(a, utc="2020-06-02T05:11:00.0000000", target=1)
        c = replace(b, utc="2020-06-02T05:13:00.0000000", target=4)
        d = replace(a, utc="2020-06-02T05:14:00.0000000")
        self.assertEqual(
            list(np.brackets([a, b, c, d])), [(1, 0, 3, 0.25), (2, 0, 3, 0.75)]
        )
