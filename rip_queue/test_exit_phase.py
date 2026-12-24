import unittest

import numpy as np

from quantum.electron_current.collision_light import readout, records
from . import exit_phase as phase
from .g_return import polarimeter


class ExitPhase(unittest.TestCase):
    def test_other_beams_selects_neither_54_nor_small_control(self):
        from .phase_transfer import training_pairs

        class Fake:
            def training_mask(self, panel):
                return panel

        beams = {
            key: Fake() for key in ("34-50", "36-16.5", "34-54.4", "g2-54.4", "12-50")
        }
        self.assertEqual(
            training_pairs(beams, "other-beams"),
            [(beams["34-50"], "all"), (beams["36-16.5"], "all")],
        )

    def test_compression_preserves_the_shared_low_frequency_coefficients(self):
        from .phase_transfer import retained

        x = np.arange(1.0, 13.0)
        np.testing.assert_array_equal(retained(x, 4, "low"), [0, 1, 2, 3])
        np.testing.assert_array_equal(retained(-x, 4, "largest"), [8, 9, 10, 11])

    def test_equal_impact_path_and_time_scaling(self):
        names = [(j, 2, j + 1, 0) for j in range(9)]
        unchanged = phase.sine_profiles(names, "spin", 7, 3)
        scaled = phase.sine_profiles(names, "spin", 7, 3, 54.4 / 4, "transit")
        # A half-speed projectile has twice the transit time. The same
        # physical range now ends at half the former angular coordinate.
        np.testing.assert_allclose(scaled[:4], 2 * unchanged[1:8:2], atol=1e-14)
        np.testing.assert_allclose(scaled[4:], 0, atol=1e-14)
        np.testing.assert_allclose(
            phase.sine_profiles(names, "spin", 7, 3, 54.4, "transit"),
            unchanged,
            atol=1e-14,
        )

    def test_reserved_angles_hide_both_photon_and_electron_readings(self):
        run = readout.archive(records.NOMINAL)
        rows = [
            dict(
                angle=a,
                channel="two_p",
                data=dict(observed=1.0, lower=0.0, upper=2.0),
                bars=1,
                reference=1.0,
            )
            for a in (10, 90, 140)
        ]
        model = phase.PhaseFit(run, rows, 0, 4, "branch")
        for panel, omit in (
            ("hold-forward", (10,)),
            ("hold-backward", (140,)),
            ("hold-ends", (10, 140)),
            ("angle-20", (20,)),
        ):
            mask = model.training_mask(panel)
            for i, index in enumerate(model.ix[0]):
                self.assertEqual(
                    mask[i], model.mask[i] and model.angles[index] not in omit
                )

    def test_sine_profiles_share_one_law_across_J_and_vanish_at_outer_edge(self):
        names = [(j, 2, j + 1, 0) for j in range(9)]
        matrix = phase.sine_profiles(names, "spin", 7, 3)
        self.assertEqual(matrix.shape, (9, 3))
        np.testing.assert_allclose(matrix[8], 0, atol=1e-14)
        np.testing.assert_allclose(matrix[1, 0], np.sin(2 * np.pi / 9))
        np.testing.assert_allclose(matrix[1, 2], np.sin(6 * np.pi / 9))
        with self.assertRaises(ValueError):
            phase.sine_profiles(names, "spin", 7, 9)

    def test_only_excited_exits_rotate_and_each_open_flux_is_unchanged(self):
        run = readout.archive(records.NOMINAL)
        names = [(2, 1, 2, 0), (3, 2, 4, 1)]
        shifted = phase.rotate(run, 54.4, names, [np.pi, 0.25])
        for j, block in run["partials"]["54.4"].items():
            other = shifted["partials"]["54.4"][j]
            for a, b in zip(block["columns"], other["columns"], strict=True):
                self.assertEqual(a[:2] + a[4:], b[:2] + b[4:])
                for spin in (0, 1):
                    x, y = complex(*a[2 + spin]), complex(*b[2 + spin])
                    self.assertAlmostEqual(abs(x), abs(y))
                    key = (int(j), *a[:2], spin)
                    if key not in names:
                        self.assertEqual(x, y)
                    else:
                        self.assertAlmostEqual(
                            y, x * np.exp(1j * [np.pi, 0.25][names.index(key)])
                        )
        with self.assertRaises(ValueError):
            phase.rotate(run, 54.4, [(1, 0, 1, 0)], [0.1])

    def test_signed_observables_and_derivatives_against_direct_detector(self):
        run = readout.archive(records.NOMINAL)
        rows = [
            dict(
                angle=20,
                channel=k,
                data=dict(observed=1.0, lower=0.0, upper=2.0),
                bars=1,
                reference=1.0,
            )
            for k in ("two_s", "s_over_p", "lam", "real", "imag")
        ]
        model = phase.PhaseFit(run, rows, 0, 4, "branch")
        x = np.linspace(-0.15, 0.12, model.size)
        y, jac = model.evaluate(x)
        wave = phase.rotate(run, 54.4, model.names, model.phase @ x)
        v = readout.intensities(wave, 54.4, 20)
        v["s_over_p"] = v["two_s"] / v["two_p"]
        expected = [v[r["channel"]] for r in rows] + [
            r["prediction"] for r in polarimeter(wave)
        ]
        np.testing.assert_allclose(y, expected, atol=1e-12)
        for direction in np.eye(model.size):
            a, b = [model.evaluate(x + h * direction)[0] for h in (1e-6, -1e-6)]
            np.testing.assert_allclose(jac @ direction, (a - b) / 2e-6, atol=1e-8)
