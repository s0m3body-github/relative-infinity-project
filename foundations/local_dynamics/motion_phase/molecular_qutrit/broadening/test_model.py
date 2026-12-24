"""Numerical cross-checks using a full three-by-three matrix exponential."""

import csv
import json
import unittest
import numpy as np
from scipy.linalg import expm
from . import forecast, line, pulses, thermal
from .controls import ANALYZERS


class ThermalPropagation(unittest.TestCase):
    def test_control_selected_finite_readout_against_frozen_forecasts(self):
        p = json.loads(line.CALIBRATION.read_text())
        with line.CALIBRATION.with_name("window_forecasts.csv").open() as stream:
            data = list(csv.DictReader(stream))
        for mode in ("window", "central"):
            for i, prep in enumerate(("measured", "pulses")):
                rows = [v for v in data if (v["readout"], v["prep"]) == (mode, prep)]
                self.assertEqual([v["state"] for v in rows], list(line.STATES))
                v = rows[0]
                result = forecast.predict(
                    p["free"]["width_MHz"],
                    p["scan_offset_MHz"],
                    float(v["r"]),
                    mode,
                    p["free"]["origin_us"],
                    float(v["spacing"]),
                    v["clock"],
                )
                for route in ("A", "B"):
                    np.testing.assert_allclose(
                        result[route][i],
                        [float(v[route]) for v in rows],
                        rtol=0,
                        atol=2e-12,
                    )

    def test_hahn_path_from_full_pulse_matrices(self):
        for d in (-1.32, -0.22, 0, 0.41, 1.17):
            omega = 0.5 / thermal.PI_TIME
            h = np.pi * np.array([[-d, omega], [omega, d]])
            a = expm(-1j * h * (thermal.PI_TIME / 2))[:, 0]
            flip = expm(-1j * h * thermal.PI_TIME)
            # The refocused path reverses the order of the coherence's two levels.
            refocused = flip[0, 1] * flip[1, 0].conjugate() * a[1] * a[0].conjugate()
            self.assertLess(abs(2j * refocused - thermal.kernel(d)), 2e-15)

    def test_one_shared_shift_at_common_resonance(self):
        for r in (-1, 1):
            for spacing in (0.36, 1.08):
                pred = forecast.predict(
                    [0.75, 0.24], [0, 0], r, "line", [0, 0], spacing
                )
                np.testing.assert_allclose(pred["A"], pred["B"], rtol=0, atol=2e-15)

    def test_detuned_full_matrix_and_scalar(self):
        ds = (-0.43, 0.67)
        levels = np.array((0, ds[0], sum(ds)))
        for seq in (pulses.A, pulses.B):
            target = np.eye(3, dtype=complex)
            for i, angle, phase in seq:
                d = angle * pulses.PI_TIME
                h = np.diag(2 * np.pi * levels).astype(complex)
                h[i + 1, i] = np.pi / (2 * pulses.PI_TIME) * np.exp(1j * np.pi * phase)
                h[i, i + 1] = h[i + 1, i].conjugate()
                wait = np.diag(np.exp(-1j * np.pi * (0.54 - d) * levels))
                target = wait @ expm(-1j * d * h) @ wait @ target
            np.testing.assert_allclose(
                pulses.propagate(*ds, seq, 0.54), target, atol=2e-14
            )
            np.testing.assert_allclose(
                line.pulse([0, 1, 0], levels, seq, 0.54), target[:, 1], atol=2e-14
            )

    def test_storage_pulses_on_resonance(self):
        for k, (active, seq) in ANALYZERS.items():
            z = np.zeros((3, 3), complex)
            z[active, active] = 1
            z[active + 1, active + 1] = -1
            u = pulses.propagate(0.0, 0.0, seq)
            actual = u.conj().T @ z @ u
            if seq:
                i, j = int(k[0]), int(k[1])
                z[:] = 0
                z[i, j] = 1j if k.endswith("Im") else 1
                z[j, i] = z[i, j].conjugate()
            np.testing.assert_allclose(actual, z, atol=2e-15)

    def test_carrier_ensemble_and_calibration(self):
        p = json.loads(line.CALIBRATION.read_text())
        for model in ("shared", "free", "profile-measured", "profile-pulses"):
            family, r, spacing, clock, prep = line.carrier_parameters(model)
            z = forecast.predict(
                p[family]["width_MHz"],
                p["scan_offset_MHz"],
                r,
                "line",
                p[family]["origin_us"],
                spacing,
                clock,
            )
            scalar = line.carrier_case(model)
            for route in ("A", "B"):
                np.testing.assert_allclose(
                    z[route][int(prep == "pulses")], scalar[route], atol=2e-13, rtol=0
                )
        self.assertAlmostEqual(thermal.kernel(0.0), 1.0)
        self.assertAlmostEqual(thermal.kernel(0.22).conjugate(), thermal.kernel(-0.22))
