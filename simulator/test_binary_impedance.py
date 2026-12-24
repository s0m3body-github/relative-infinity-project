from fractions import Fraction
from cmath import exp
from math import pi
import unittest

from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
    impedance,
    impedance_records as data,
    material,
)


class StellarImpedance(unittest.TestCase):
    def test_lossless_junction_and_reciprocal_storage(self):
        for a, b in ((1, 1), (2, 5), (11, 1)):
            r = impedance.reflection(a, b)
            self.assertEqual(r, -impedance.reflection(b, a))
            self.assertEqual(r**2 + Fraction(4 * a * b, (a + b) ** 2), 1)
            self.assertEqual(impedance.delayed_share(a, b), r**2 / 4)
        self.assertEqual(impedance.delayed_share(3, 3), 0)
        with self.assertRaises(ValueError):
            impedance.reflection(0, 1)

    def test_source_transfer_has_correct_phase_and_both_limits(self):
        # A quarter-wave delay at radiation frequency and a zero-time second path.
        period, m1, m2 = 8, 1, 3
        share = float(impedance.delayed_share(m1, m2))
        value = impedance.transfer(period, m1, m2, 1, 0)
        self.assertAlmostEqual(value.real, 1 - share * 3 / 4)
        self.assertAlmostEqual(value.imag, -share * 3 / 4)
        self.assertEqual(value, impedance.transfer(period, m2, m1, 0, 1))
        self.assertEqual(impedance.transfer(period, 1, 1, 2, 5), 1)
        self.assertEqual(impedance.transfer(period, 1, 3, 0, 0), 1)
        self.assertAlmostEqual(impedance.transfer(period, m1, m2, 1, 0, harmonic=0), 1)

    def test_source_pays_for_both_streams_and_the_two_port_phases(self):
        share = impedance.delayed_share(1, 3)
        taps = (1 - share, 3 * share / 4, 0, share / 4)
        right = left = (Fraction(0),) * 3
        emitted = [[], []]
        for tick, drive in enumerate((1, 0, -1, 0) * 3 + (0, 0, 0)):
            before = sum(x * x for x in right + left) / 2
            emitted[0].append(left[0] + taps[0] * drive)
            emitted[1].append(right[-1] + taps[-1] * drive)
            right, left, work, outgoing = material.line_step(taps, right, left, drive)
            self.assertEqual(
                sum(x * x for x in right + left) / 2 - before, work - outgoing
            )
            self.assertEqual(outgoing, sum(port[tick] ** 2 for port in emitted) / 2)
        self.assertEqual(sum(x * x for x in right + left), 0)
        wave = impedance.transfer(8, 1, 3, 1, 3)

        def coefficient(port):
            return sum(port[i] * exp(-1j * pi * i / 2) for i in range(8, 12)) / 2

        self.assertAlmostEqual(coefficient(emitted[0]), wave)
        self.assertAlmostEqual(
            coefficient(emitted[1]) * exp(3j * pi / 2), wave.conjugate()
        )

    def test_whole_box_contains_interior_rates_and_signed_phase(self):
        masses = ((0.217, 0.277), (0.45, 0.53))
        radii = ((0.0347, 0.0395), (0.0122, 0.0162))
        bounds = impedance.bounds(765.2064554, masses, radii, 1)
        for i in range(33):
            frac = [((i * k) % 33) / 32 for k in (1, 7, 13, 17, 19)]
            inputs = [a + (b - a) * t for (a, b), t in zip(masses + radii, frac)]
            result = impedance.circular(765.2064554, *inputs, frac[-1])
            self.assertAlmostEqual(
                result["reference"] / result["directional"], 1, places=12
            )
            self.assertAlmostEqual(
                result["candidate"] / result["energy_balance"]["decay_from_work"],
                1,
                places=12,
            )
            for key in ("candidate", "own_clock", "quarter", "reference", "phase_rad"):
                self.assertLessEqual(bounds[key][0], result[key])
                self.assertGreaterEqual(bounds[key][1], result[key])
        self.assertEqual(impedance.share_range((1, 3), (2, 4))[0], 0)

    def test_repair_keeps_both_calibration_cost_and_the_eleven_eclipse_failure(self):
        result = data.eclipse()
        obs = result["metrics"]
        self.assertEqual(
            (result["status"], result["standard"]["status"]), ("PASS", "PASS")
        )
        self.assertGreater(
            result["one_error_outer"]["candidate"][0] * 1e12, obs["observed_high"]
        )
        self.assertTrue(
            obs["observed_low"]
            < result["one_error_reference_example"]["reference"] * 1e12
            < obs["observed_high"]
        )
        self.assertGreater(
            result["enclosure"]["own_clock"][0] * 1e12, obs["observed_high"]
        )
        self.assertLess(result["enclosure"]["phase_rad"][1], 0)
        cut = result["primary_mass_cut"]
        self.assertGreater(
            cut["outer"]["candidate"][0] * 1e12, obs["observed_high"] + 0.09
        )
        self.assertTrue(
            obs["observed_low"]
            < cut["linked_example"]["reference"] * 1e12
            < obs["observed_high"]
        )
        self.assertTrue(
            cut["K2_cut_range_km_s"][0]
            < cut["K2_central_km_s"]
            < cut["K2_cut_range_km_s"][1]
        )
        linked = result["linked_optical_inputs"][-1]
        self.assertTrue(
            obs["observed_low"] < linked["candidate"] * 1e12 < obs["observed_high"]
        )
        self.assertGreater(linked["quarter"] * 1e12, obs["observed_high"])
        self.assertLess(abs(result["witness_primary_velocity_km_s"] - 616.9), 5)
        for squares in result["eclipse_squares"]["synchronous_example"].values():
            self.assertLess(squares[0], result["eclipse_thresholds"][0])
            self.assertGreater(squares[1], result["eclipse_thresholds"][1])
        pulsar = data.j0348()
        self.assertEqual(
            (pulsar["status"], pulsar["standard"]["status"]), ("PASS", "GAP")
        )
        self.assertGreater(
            abs(pulsar["comparison"]["points"][0]["hajduch_minus_observed"]), 20
        )
        self.assertAlmostEqual(
            pulsar["spectral_alternative"]["candidate"] * 1e15, -221.10, places=2
        )

    def test_new_pulsar_is_sensitive_to_distance_and_weakly_sensitive_to_the_law(self):
        primary, alternate = data.j1012("vlbi"), data.j1012("epta")
        for key in ("candidate", "reference"):
            self.assertEqual(primary["nominal"][key], alternate["nominal"][key])
        self.assertEqual(
            (primary["status"], primary["standard"]["status"]), ("PASS", "PASS")
        )
        self.assertEqual(
            (alternate["status"], alternate["standard"]["status"]), ("GAP", "GAP")
        )
        self.assertGreater(alternate["metrics"]["minimum_gap"], 1.25)
        self.assertAlmostEqual(primary["epta_apparent_with_vlbi_fs"], -14.3)
        self.assertLess(
            abs(primary["comparison"]["points"][0]["hajduch_minus_standard"]), 0.007
        )

    def test_other_binary_clocks_and_original_alternate_calibrations(self):
        control = data.additional_clocks()
        r = control["j1738"]
        self.assertTrue(
            r["common_band"][0] < r["orbit"]["candidate"] * 1e15 < r["common_band"][1]
        )
        self.assertLess(abs(control["j1539"]["candidate"]["log_g"] - 7.75), 0.12)
        for key in ("b1913", "j1757_at_15_kpc", "j0737_previous_axis_example"):
            row = control["eccentric"][key]
            self.assertLess(
                max(map(abs, row["candidate_minus_observed"])), 2 * row["sd"]
            )
        self.assertGreater(
            abs(control["eccentric"]["j1757"]["reference_minus_observed"]), 4
        )
