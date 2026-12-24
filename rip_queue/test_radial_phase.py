import unittest
import numpy as np
from scipy.integrate import quad
from scipy.special import spherical_jn
from quantum.electron_current.collision_light import readout, records
from . import radial_phase as radial
from .exit_phase import PhaseFit, rotate


class RadialPhase(unittest.TestCase):
    def test_wave_integrated_against_standing_wave_squared(self):
        for ell in (0, 1, 7, 21):
            for k in (0.67, 1.8, 2.569):
                for r in (1.0, 7.0, 16.0):
                    target = quad(
                        lambda u: 2 * k * u * u * spherical_jn(ell, k * u) ** 2 / r,
                        0,
                        r,
                        epsabs=1e-14,
                    )[0]
                    self.assertAlmostEqual(
                        radial.kernel("ball", ell, k, r), target, places=12
                    )
        self.assertAlmostEqual(radial.kernel("sheet", 0, 2.0, 4.0), np.sin(8.0) ** 2)
        with self.assertRaises(ValueError):
            radial.kernel("ball", 1, 0.0, 1.0)

    def test_ray_chord_and_barrier(self):
        self.assertEqual(radial.kernel("ray", 4, 2.0, 2.0), 0.0)
        self.assertAlmostEqual(radial.kernel("ray", 1, 1.0, 2.5), 0.8)
        self.assertGreater(radial.kernel("ball", 4, 2.0, 2.0), 0.0)

    def test_folds_protect_targets_both_detectors_and_nearby_experiment(self):
        keys = [
            "34-54",
            "36-54",
            "34-54.4",
            "36-54.4",
            "34-16.5",
            "34-30",
            "34-50",
            "34-100",
            "12-50",
            "g2-50",
        ]
        self.assertEqual(
            radial.train_keys(keys, "pair"), ["34-16.5", "34-30", "34-50", "34-100"]
        )
        self.assertEqual(
            radial.train_keys(keys, "54.4"),
            ["34-54", "36-54", "34-16.5", "34-30", "34-50", "34-100"],
        )
        self.assertFalse(
            any(k.startswith(("12-", "g2-")) for k in radial.train_keys(keys, "all"))
        )
        with self.assertRaises(ValueError):
            radial.train_keys(keys, "unknown")

    def test_elastic_is_an_unchanged_control(self):
        run = readout.archive(records.NOMINAL)
        rows = [
            dict(
                angle=20,
                channel="elastic",
                data=dict(observed=2.0, lower=1.0, upper=3.0),
                bars=1,
                reference=2.0,
            )
        ]
        model = PhaseFit(run, rows, 0, 4, "branch")
        y, jac = model.evaluate(np.ones(model.size))
        self.assertAlmostEqual(y[0], readout.intensities(run, 54.4, 20)["elastic"])
        np.testing.assert_array_equal(jac[0], 0)

    def test_profiles_use_exit_momentum_and_full_complex_readout(self):
        run = readout.archive(records.NOMINAL)
        rows = [
            dict(
                angle=100,
                channel="excitation",
                data=dict(observed=2.0, lower=1.0, upper=3.0),
                bars=1,
                reference=2.0,
            )
        ]
        model = PhaseFit(run, rows, 0, 8, "spin")
        model.phase = radial.profile(model, 54.4, "ball", "split", (2.0, 4.0))
        x = np.linspace(-0.02, 0.04, 8)
        for i, (_, a, l, s) in enumerate(model.names):
            k = np.sqrt(2 * 54.4 / readout.HARTREE_EV) * model.speed[0, a]
            self.assertAlmostEqual(
                model.phase[i].sum(),
                sum(radial.kernel("ball", l, k, r) for r in (2.0, 4.0)),
                places=9,
            )
        wave = rotate(run, 54.4, model.names, model.phase @ x)
        y, jac = model.evaluate(x)
        self.assertAlmostEqual(y[0], readout.intensities(wave, 54.4, 100)["excitation"])
        diff = (model.evaluate(x + 1e-7)[0] - model.evaluate(x - 1e-7)[0]) / 2e-7
        np.testing.assert_allclose(jac.sum(axis=1), diff, atol=2e-8)
