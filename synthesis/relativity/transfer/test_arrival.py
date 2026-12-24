import unittest
import numpy as np
from . import arrival as a


class Arrival(unittest.TestCase):
    def test_control(self):
        z = a.load()
        for name, old in [
            ("tensor", "tensor"),
            ("zero", "zero"),
            ("breathing", "breathing_from_L1"),
        ]:
            result = a.score(a.project(z, 1.0, name), 1)
            ref = a.DATA["subbands"][old]
            for k in (
                "squared_distance",
                "threshold",
                "squared_distance_with_calibration",
            ):
                self.assertAlmostEqual(result[k], ref[k], places=8)
            np.testing.assert_allclose(
                result["observed_minus_forecast_by_band"],
                ref["observed_minus_forecast_by_band"],
                atol=1e-10,
            )
            np.testing.assert_allclose(
                result["covariance"], ref["covariance_I_then_Q"], atol=1e-10
            )
        self.assertRaises(ValueError, a.reduce, [])

    def test_light_paths(self):
        z = a.load()
        fit = a.project(z, 1.0, "arms")
        fixed = a.project(z, 1.0, "tensor")
        shift = (fixed[0] - fit[0]).sum()
        np.testing.assert_allclose(
            [shift.real, shift.imag],
            a.DATA["sensitivities"]["single_round_trip_forecast_shift"],
            atol=1e-11,
        )
        self.assertAlmostEqual(
            abs((a.project(z, 0.0, "zero") - a.project(z, 2.0, "zero"))).max(), 0.0
        )

    def test_synthetic(self):
        rng = np.random.default_rng(42)
        pol = rng.normal(size=(2, len(a.FREQ))) + 1j * rng.normal(size=(2, len(a.FREQ)))
        for law in ["tensor", "vector", "arms"]:
            for slow in [0.0, 0.75, 1.0, 2.0]:
                patterns = a.response(law, slow)
                z = np.einsum("sij,ij->sj", patterns, pol)
                z *= np.exp(
                    -2j * np.pi * a.FREQ[None, :] * (slow - 1) * a.DELTA[:, None]
                )
                forecast = a.project(z[None], slow, law)
                self.assertLess(abs(forecast.sum(axis=1)).max(), 2e-12)
