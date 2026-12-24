"""Independent propagation, conditioning, and structural checks."""

import unittest
from fractions import Fraction as Q
from math import factorial, pi, sqrt
import numpy as np
from scipy.linalg import expm
from .algebra import count
from .cavity import EX, HERE, infer_gap, table, wing_model
from .loop import launch, recipe


class PreparedTests(unittest.TestCase):
    def test_inversion_from_dressed_spectra(self):
        for r in table(HERE / "data/dispersive.csv"):
            d0, chi = float(r["detuning_MHz"]), float(r["shift_MHz"])
            for convention in ("bare", "fixed cavity", "two dressed"):
                g = infer_gap(d0, chi, convention=convention) / 2
                d = {
                    "bare": d0,
                    "fixed cavity": d0 - g * g / d0,
                    "two dressed": sqrt(d0 * d0 - 4 * g * g),
                }[convention]
                single = np.linalg.eigvalsh([[0, g], [g, -d]])
                two = np.diag([0.0, -d, -2 * d - 200]) + sqrt(2) * g * (
                    np.eye(3, k=1) + np.eye(3, k=-1)
                )
                self.assertAlmostEqual(
                    single.sum() - np.linalg.eigvalsh(two)[1], chi, places=10
                )

    def test_energy_conservation_constraints(self):
        self.assertEqual(count(3, {(0, 1), (1, 2)}), (5, 6))
        self.assertEqual(count(3, {(0, 1), (1, 2)}, superpose=False), (5, 21))
        x = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
        y = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]])
        h = x + y
        g = 2 * x + 3 * y
        v = np.array([1, 0, 1j]) / sqrt(2)
        self.assertAlmostEqual(np.vdot(v, 1j * (g @ h - h @ g) @ v).real, 1.0)

    def test_four_control_identity(self):
        for v in (Q(-3, 11), Q(0), Q(4, 7)):
            f2 = lambda u: Q(7, 3) ** 2 + (Q(13, 2) * u - v) ** 2
            s = lambda u: (f2(u) + f2(-u)) / 2
            self.assertEqual((4 * s(Q(1, 9)) - s(Q(2, 9))) / 3, f2(0))
        # Certificate for the two-sided sampling radius in the alternation check.
        x = 2 * 1000 * Q(62, 1000) ** 2
        self.assertGreater(sum(x**j / factorial(j) for j in range(22)), 2000)

    def test_wing_calibration_excludes_hidden_observations(self):
        data = np.loadtxt(
            EX / "detuning/data/swap_counts.csv", delimiter=",", skiprows=1
        )
        settings = np.unique(data[:, 0])
        durations = np.unique(data[:, 1])
        train = data[:, 2:7].mean(axis=1).reshape(len(settings), len(durations)) / 200
        original = wing_model(settings, durations, train)
        hidden = abs(settings - 0.47) < 0.01499
        self.assertEqual(hidden.sum(), 11)
        train[hidden, :] = np.nan
        train[:, durations > 196] = np.nan
        masked = wing_model(settings, durations, train)
        for before, after in zip(original, masked, strict=True):
            np.testing.assert_array_equal(before, after)

    def test_preparation_selects_translation_mode(self):
        for offset, m in ((0, 0), (0.5, 2), (-0.5, 1)):
            for flux in (0, 0.14, -0.371, 1.0):
                v = (
                    recipe(flux, offset)
                    * np.exp(-2j * pi * flux * np.arange(3) / 3)
                    / sqrt(3)
                )
                amp = np.fft.fft(v) / sqrt(3)
                self.assertAlmostEqual(abs(amp[m]), 1)
        for g in (2, 4):
            h = np.array([[0, 1, 1], [1, 0, 0], [1, 0, 0]])
            np.testing.assert_allclose(
                launch(g, 40), expm(-2j * pi * 0.040 * g * h)[:, 0], atol=1e-15
            )
        # Same pulse spectra in a different order give different outcomes.
        x = np.array([[0, 1], [1, 0]])
        z = np.diag([1, -1])
        u = expm(-1j * pi * x / 4)
        v = expm(-1j * pi * z / 4)
        state = np.array([1, 1]) / sqrt(2)
        self.assertAlmostEqual(abs((u @ v @ state)[0]) ** 2, 1)
        self.assertAlmostEqual(abs((v @ u @ state)[0]) ** 2, 0.5)


if __name__ == "__main__":
    unittest.main()
