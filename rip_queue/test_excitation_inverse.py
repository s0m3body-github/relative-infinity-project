"""Conservation and readout checks for the 54.4 eV inverse experiment."""

import unittest
import numpy as np
from quantum.electron_current.collision_light import readout, records
from . import excitation_inverse as inv
from . import radial_supply as supply


class Inverse(unittest.TestCase):
    def setUp(self):
        run = readout.archive(records.NOMINAL)
        rows = [
            dict(
                angle=a,
                channel=c,
                bars=1,
                reference=1.0,
                data=dict(observed=1.0, lower=0.9, upper=1.1),
            )
            for a in (10, 20, 40, 60, 70, 80, 90, 100, 120, 140)
            for c in ("two_s", "two_p", "excitation", "lam", "real", "imag", "s_over_p")
        ]
        self.beam = inv.Beam(run, rows, 5)
        self.x = np.random.default_rng(42).normal(0, 0.002, self.beam.dim)

    def test_scale_free_and_absolute_floors(self):
        angles, h, w, k = inv.shapes()
        self.assertEqual(len(angles), 9)
        i, j = angles.index(20), angles.index(60)
        self.assertAlmostEqual((h[i] - w[i]) / (h[j] + w[j]), 99.27884615)
        self.assertAlmostEqual(k[i] / k[j], 106.42673522)
        self.assertGreater(0.0098 / (h[j] + w[j]), 1.1 * 0.678 * np.pi)

    def test_analytic_detector_and_full_projector(self):
        b = self.beam
        for donor in ["elastic", "other"]:
            wave, costs = b.restore(self.x, donor)
            self.assertLess(costs["defect"], 1e-12)
            self.assertGreaterEqual(costs["remaining_min"], 0)
            y, jac = b.readings(self.x)
            direct, _ = supply.counts(wave, supply.project(wave, 320))
            self.assertAlmostEqual(y[-1], direct["two_p"], places=9)
            for i, r in enumerate(b.det.rows):
                v = readout.intensities(wave, 54.4, r["angle"])
                v["s_over_p"] = v["two_s"] / v["two_p"]
                self.assertAlmostEqual(y[i], v[r["channel"]], places=10)
                if donor == "other":
                    self.assertEqual(
                        v["elastic"],
                        readout.intensities(b.run, 54.4, r["angle"])["elastic"],
                    )
            for a, h in zip(inv.shapes()[0], y[-10:-1], strict=True):
                self.assertAlmostEqual(
                    h, readout.intensities(wave, 54.4, a)["two_p"] / y[-1], places=10
                )
            dx = np.linspace(-0.2, 0.3, b.dim)
            delta = (
                b.readings(self.x + 1e-7 * dx)[0] - b.readings(self.x - 1e-7 * dx)[0]
            ) / 2e-7
            np.testing.assert_allclose(delta, jac @ dx, atol=2e-7, rtol=1e-6)
            self.assertAlmostEqual(
                costs["visible_distance_sq"], float(self.x @ self.x), places=11
            )

    def test_infeasible_column_rejected(self):
        for donor in ["other", "elastic"]:
            with self.assertRaises(ValueError):
                self.beam.restore(self.x * 3000, donor)
