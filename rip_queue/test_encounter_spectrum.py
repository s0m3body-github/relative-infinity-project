"""Regression cases for a whole-encounter switch in electron–hydrogen collisions."""

import math
import unittest

import numpy as np
from quantum.electron_current.collision_light.response.distorted_return import (
    encounter_spectrum as law,
)


class FractionTests(unittest.TestCase):
    def test_different_yields_mix_before_detector_division(self):
        pair = np.array([[1.0, 1.0, 6.0, 3.0]])
        self.assertAlmostEqual(law.detector(pair, 0.5)[0], 1.75)
        with self.assertRaises(ValueError):
            law.detector(pair, 1.1)

    def test_signed_ratio_bands_can_bound_both_ends(self):
        pair = np.array([[0.0, 1.0, 2.0, 2.0], [1.0, 1.0, 0.0, 1.0]])
        result = law.window(pair, [0.4, 0.4], [1.1, 0.9])
        self.assertTrue(result["feasible"])
        np.testing.assert_allclose(result["bounds"], [0.25, 0.6])
        self.assertEqual(result["lower_row"], [0, "low"])
        self.assertEqual(result["upper_row"], [1, "low"])
        self.assertFalse(law.window(pair, [0.95, 0.9], [1.0, 1.0])["feasible"])
        self.assertFalse(law.window([[2.0, 1.0, 2.0, 1.0]], [0.0], [1.0])["feasible"])

    def test_clipped_asymmetric_training_uses_an_absolute_detector(self):
        pair = np.array([[0.0, 1.0, 10.0, 1.0], [0.0, 1.0, 10.0, 1.0]])
        # Opposite residual signs at the optimum give squared weights 1 and 1/4.
        self.assertAlmostEqual(
            law.train(pair, [2.0, 8.0], [1.0, 6.0], [3.0, 12.0]), 0.32
        )
        pair[0, 3] = 2.0
        with self.assertRaises(ValueError):
            law.train(pair, [2.0, 8.0], [1.0, 6.0], [3.0, 12.0])


class SpectrumTests(unittest.TestCase):
    def test_atom_period_and_calibration_ambiguity(self):
        scale = ("clock", law.ION * 0.75)
        for sign in (-1, 1):
            g = law.probabilities(
                scale,
                1.0,
                0.0,
                0.14,
                sign,
                [100.0, 100.0 + scale[1], 100.0 + scale[1] / 4],
            )
            np.testing.assert_allclose(g[:2], [0.14, 0.14], atol=2e-14)
            self.assertAlmostEqual(g[2], 0.5 + sign * math.sqrt(0.14 * 0.86))

    def test_spread_extinguishes_interference_at_first_zero(self):
        scale = ("clock", law.ION * 0.75)
        energy = law.EXCITATION + scale[1] / (0.2 * 2)
        for sign in (-1, 1):
            self.assertAlmostEqual(
                law.probabilities(scale, 1.0, 0.2, 0.14, sign, [energy])[0], 0.5
            )

    def test_nonoscillatory_limits_and_domain(self):
        for power in (-2.0, 0.0, 2.0):
            g = law.probabilities(
                ("threshold", 1.0), power, 0.0, 0.25, 1, [50.0, 100.0, 150.0]
            )
            self.assertAlmostEqual(g[1], 0.25)
            self.assertEqual(np.sign(g[-1] - g[0]), np.sign(power))
        with self.assertRaises(ValueError):
            law.probabilities(("length", 1.0), 1.0, 0.0, 0.25, 1, [5.0])

    def test_threshold_gates_and_100_eV_calibration(self):
        for kind in ("competition", "absorption", "centrifugal"):
            for ell in (0, 1, 2):
                energies = [law.EXCITATION + 1e-8, 16.5, 54.4, 100.0]
                p = law.threshold_weight(kind, ell, 1.5, energies)
                self.assertTrue(np.all((0 <= p) & (p <= 1)))
                self.assertTrue(np.all(np.diff(p) >= 0))
                g = law.gated_clock(kind, ell, 1.5, 0.002, -1, energies)
                self.assertAlmostEqual(g[-1], 0.002)
                self.assertTrue(np.all(g <= p))
        x = math.sqrt(2 * (54.4 - law.EXCITATION) / law.HARTREE_EV) * 1.5
        self.assertAlmostEqual(
            law.threshold_weight("centrifugal", 1, 1.5, [54.4])[0], x * x / (1 + x * x)
        )

    def test_marked_angular_returns_mix_the_signed_counts_before_readout(self):
        from rip_queue.encounter_middle import joint_reading

        bare = {"imag": 0.5, "two_p": 2.0}
        # In a phase-locked encounter the two signs are equiprobable.
        signs = [{"imag": -0.5, "two_p": 4.0}, {"imag": 0.25, "two_p": 8.0}]
        self.assertAlmostEqual(joint_reading(bare, signs, "imag", 0.5), 0.125)
        self.assertAlmostEqual(joint_reading(bare, signs, "two_p", 0.5), 4.0)

    def test_continuous_delay_windows_cover_phase_wraps_and_both_signs(self):
        for sign in (-1, 1):
            found = law.delay_windows(
                {50.0: (0.01, 0.08), 54.4: (0.83, 1.0), 100.0: (0.0, 0.3)},
                0.15,
                sign,
                4.0,
            )
            self.assertTrue(found)
            for fs in np.linspace(0.001, 3.999, 300):
                phase = (
                    sign * math.acos(0.7)
                    + (np.array([50.0, 54.4]) - 100) * fs / law.HBAR_EV_FS
                )
                a, b = (1 - np.cos(phase)) / 2
                self.assertEqual(
                    any(lo <= fs <= hi for lo, hi in found),
                    0.01 <= a <= 0.08 and 0.83 <= b <= 1.0,
                )


class GrafeReadingsTests(unittest.TestCase):
    def test_graph_errors_and_independent_reference_curves(self):
        from quantum.electron_current.collision_light.response.distorted_return import (
            grafe30,
        )
        from rip_queue.encounter_grafe import grade

        rows = grafe30.readings()
        self.assertEqual(tuple(r["angle_deg"] for r in rows), grafe30.ANGLES)
        for r in rows:
            self.assertLess(r["lower_outer"], r["lower"])
            self.assertLess(r["lower_inner"], r["observed"])
            self.assertLess(r["observed"], r["upper_inner"])
            self.assertLess(r["upper"], r["upper_outer"])
        for name, robust in (("pecs", 8), ("ccc", 10)):
            result = grade(
                [r[name] for r in rows],
                rows,
                [(r[name + "_low"], r[name + "_high"]) for r in rows],
            )
            self.assertEqual(
                (result["passed"], result["certain_inside"], result["certain_outside"]),
                (12, robust, 0),
            )
            self.assertEqual(
                [r["angle"] for r in result["rows"] if not r["inside"]], [36]
            )


if __name__ == "__main__":
    unittest.main()
