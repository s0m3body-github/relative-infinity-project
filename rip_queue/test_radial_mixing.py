import unittest
import numpy as np
from quantum.electron_current.collision_light import readout, records
from .exit_phase import PhaseFit
from .g_return import polarimeter
from . import radial_mixing as mixing


class Mixing(unittest.TestCase):
    def test_flux_reciprocity_and_zero_phase_at_all_J(self):
        for j in (0, 1, 3, 56, 112):
            for beta in (0.0, np.pi / 4, -np.pi / 8):
                w = mixing.frame(j, beta)
                self.assertEqual(w.shape, (2 + (j > 0),) * 2)
                np.testing.assert_allclose(w.T @ w, np.eye(len(w)), atol=1e-14)
                phase = np.arange(len(w)) + 0.1
                u = (w * np.exp(1j * phase)) @ w.T
                np.testing.assert_allclose(u.T, u, atol=1e-14)
                np.testing.assert_allclose(u.conj().T @ u, np.eye(len(w)), atol=1e-14)
                if j == 0 and beta == np.pi / 4:
                    self.assertAlmostEqual(abs(((w * [1, -1]) @ w.T)[0, 1]), 1.0)

    def test_direct_and_factored_coupled_detector_and_raw_polarimeter(self):
        run = readout.archive(records.NOMINAL)
        rows = [
            dict(
                angle=100,
                channel=a,
                data=dict(observed=2.0, lower=1.0, upper=3.0),
                bars=1,
                reference=2.0,
            )
            for a in ("excitation", "two_s", "two_p", "real", "imag", "elastic")
        ]
        m = PhaseFit(run, rows, 0, 9, "spin")
        for family in ("branch", "spin"):
            for beta in (np.pi / 4, -np.pi / 8):
                coupled = mixing.transform(m, run, 54.4, beta)
                mixing.set_fields(coupled, 54.4, "ball", family, 0)
                c = np.linspace(-0.19, 0.25, coupled.size)
                wave, defect = mixing.apply(run, 54.4, m.names, coupled.phase @ c, beta)
                self.assertLess(defect, 1e-14)
                y, jac = coupled.evaluate(c)
                direct = readout.intensities(wave, 54.4, 100)
                expected = [direct[r["channel"]] for r in rows] + [
                    r["prediction"] for r in polarimeter(wave)
                ]
                np.testing.assert_allclose(y, expected, atol=1e-12)
                self.assertGreater(
                    abs(y[1] - readout.intensities(run, 54.4, 100)["two_s"]), 1e-6
                )
                dy = (
                    coupled.evaluate(c + 1e-7)[0] - coupled.evaluate(c - 1e-7)[0]
                ) / 2e-7
                np.testing.assert_allclose(jac.sum(axis=1), dy, atol=2e-8)
