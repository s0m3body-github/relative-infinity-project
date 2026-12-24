"""Independent checks for the full ephemeris reconstruction environment."""

from pathlib import Path
import unittest
import numpy as np
from jplephem.spk import SPK
from scipy.optimize import least_squares
from gravity.orbits.mercury.ranges import DAY, epv, masses
from .fit import C_HALF, NOMINAL, SPLIT, calibrate, load, mars_coefficient
from .light import J2000
from .response import BODIES, EPOCH, force_tables


class NumericalControls(unittest.TestCase):
    def test_force_matrix_against_nonlinear_pair_forces(self):
        path = Path("build/mercury/de421.bsp")
        with SPK.open(path) as ep:
            x = np.array([epv(ep, b, J2000, EPOCH) for b in BODIES])
        mu = masses("de421")
        mu[3] = mu[399] + mu[301]
        gm = np.array([mu[b] * DAY**2 for b in BODIES])
        perturb = np.random.default_rng(42).normal(size=x.shape) * 50

        def force(p):
            ans = np.zeros_like(p)
            for i in range(len(p)):
                for j in range(len(p)):
                    if i != j:
                        d = p[j] - p[i]
                        ans[i] += gm[j] * d / np.linalg.norm(d) ** 3
            return ans

        matrix, extra = force_tables(path, np.array([EPOCH]))
        linear = (matrix[0] @ perturb.ravel()).reshape(x.shape)
        np.testing.assert_allclose(
            (force(x + perturb) - force(x - perturb)) / 2, linear, rtol=3e-6, atol=2e-10
        )
        np.testing.assert_allclose(
            matrix[0] @ np.tile([1, 2, -3], len(BODIES)), 0, atol=1e-14
        )
        # Relative acceleration for every pair per unit inward lambda.
        lam = extra[0, :, 0].reshape(x.shape)
        np.testing.assert_allclose(
            lam[1:] - lam[0], -(x[1:] - x[0]) * 1e-27 * DAY**2, rtol=2e-15
        )

    def test_forecast_light_path_does_not_read_the_measured_duration(self):
        from dataclasses import replace
        from unittest.mock import patch
        from astropy.utils import iers
        from .light import observe
        from .records import range_rows

        iers.conf.auto_download = False
        kernel = Path("build/mercury/de421.bsp")
        sample = range_rows()[::40]
        with patch(
            "gravity.orbits.linear_tide.cassini.light.range_rows", return_value=sample
        ):
            reference = observe(kernel)["model"]
        masked = [replace(r, echo=float("nan")) for r in sample]
        with patch(
            "gravity.orbits.linear_tide.cassini.light.range_rows", return_value=masked
        ):
            result = observe(kernel)["model"]
        np.testing.assert_array_equal(result, reference)

    def test_independent_huber_fit(self):
        fixed = mars_coefficient()[0]
        rows = [d for d in load() if d.utc < SPLIT]
        X = np.array([[d.partial[k] for k in NOMINAL] for d in rows])
        y = np.array([d.observed - fixed * d.partial["lambda27"] for d in rows])
        scale = np.array([d.scale for d in rows])
        multiplicity = np.array([d.multiplicity for d in rows])
        radio = np.array([d.kind == "range" for d in rows])

        def objective(b):
            z = (X @ b - y) / scale
            ix = radio & (abs(z) > 1.5)
            z[ix] = np.sign(z[ix]) * np.sqrt(3 * abs(z[ix]) - 2.25)
            return np.r_[z / np.sqrt(multiplicity), b[-1] / (C_HALF * 1e-8)]

        result = least_squares(
            objective, np.zeros(len(NOMINAL)), x_scale="jac", xtol=1e-12, ftol=1e-13
        )
        self.assertTrue(result.success)
        p = calibrate(rows, fixed)
        np.testing.assert_allclose(
            X @ (result.x - [p[k] for k in NOMINAL]), 0, atol=0.003
        )
