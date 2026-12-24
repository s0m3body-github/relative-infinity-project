"""Cross-check the interpretation of the probability table and archived witnesses."""

import json
from pathlib import Path
import unittest
import numpy as np
from ..broadening import line, controls, forecast
from . import response, probe, indistinguishable
from .bounds import coarsen, covariance, observations
from .mixture import invariant


class MolecularPairing(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = response.coefficients(64, 10, "center", 0.54)

    def test_independent_law_reproduces_separate_propagator(self):
        p = json.loads(line.CALIBRATION.read_text())
        for m, mode in enumerate(response.MODES[:3]):
            args = (
                p["free"]["width_MHz"],
                p["scan_offset_MHz"],
                0.0,
                mode,
                p["free"]["origin_us"],
                0.54,
                "center",
                (481, 181),
            )
            targets = forecast.predict(*args)
            vector = np.c_[
                controls.simulate(*args).reshape(2, 24), targets["A"], targets["B"]
            ]
            np.testing.assert_allclose(
                self.data[m].mean(axis=(-2, -1)), vector, rtol=0, atol=5e-9
            )

    def test_nested_bins_and_receiver_normalization(self):
        p = json.loads(line.CALIBRATION.read_text())
        for active in (0, 1):
            _, w, f, ix = response.grid(
                32,
                8,
                p["scan_offset_MHz"][active],
                p["free"]["width_MHz"][active],
                p["free"]["origin_us"][active],
                active,
            )
            np.testing.assert_allclose(np.add.reduceat(w, ix), 1.0, atol=1e-14)
            np.testing.assert_allclose(f.sum(axis=1) / 32, 1.0, atol=1e-12)
        response32 = coarsen(self.data[0, 1], 32)
        masses = np.arange(1024).reshape(32, 32)
        masses = masses / masses.sum()
        lifted = masses.repeat(2, axis=0).repeat(2, axis=1) / 4
        np.testing.assert_allclose(
            np.sum(self.data[0, 1] * lifted, axis=(-1, -2)),
            np.sum(response32 * masses, axis=(-1, -2)),
            atol=1e-12,
        )

    def test_two_joint_distributions_and_reserved_route(self):
        pair = json.loads(Path(__file__).with_name("paired_ensembles.json").read_text())
        mats = [probe.mass(pair["witnesses"][s]) for s in ("plus", "minus")]
        y, b = observations()
        select = indistinguishable.pulse_profile(64, 0.0, 0.36, 0.5)
        preds = []
        for m in mats:
            self.assertGreater(m.min(), 0)
            for axis in (0, 1):
                np.testing.assert_allclose(m.sum(axis=axis), 1 / 64, rtol=0, atol=2e-10)
            self.assertAlmostEqual(covariance(64) @ m.ravel(), 0.0, places=9)
            np.testing.assert_allclose(
                select @ m, select.mean() / 64, atol=2e-10, rtol=0
            )
            preds.append(self.data[0, 1].reshape(34, -1) @ m.ravel())
        a, z = preds
        np.testing.assert_allclose(np.delete(a - z, 28), 0.0, atol=2e-8)
        self.assertLess(max(abs(np.delete((a - y) / b, 28))), 1)
        self.assertGreater(a[28] - a[33], 0.09)
        self.assertLess(z[28] - z[33], -0.09)
        self.assertLess(abs(z[28] - y[28]), b[28])
        self.assertGreater(abs(a[28] - y[28]), b[28])
        scores = probe.probe(mats)
        self.assertLess(
            max(
                abs(q["difference"])
                for q in scores
                if q["protocol"] == "archived half pulse"
            ),
            2e-10,
        )
        self.assertGreater(max(abs(q["difference"]) for q in scores), 0.19)

    def test_control_residual_floor(self):
        _, data = invariant()
        lower = max(float(abs(m) / b) for m, b in data.values())
        self.assertAlmostEqual(lower, 0.5883338334445184)
