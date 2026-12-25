"""Independent checks from the problem statement and manufactured fields."""

import unittest

import numpy as np

from .blind_fd import _read, _rhs, solve


class WaveClockTests(unittest.TestCase):
    def test_pde_on_periodic_waves(self):
        # Unequal intensities exercise both signs of the current term.
        h = 2 * np.pi / 128
        x = h * np.arange(128)
        u = 0.8 * np.exp(1j * x)
        v = 0.4j * np.exp(-2j * x)
        m = 1 + 0.2 * np.sin(x)
        lam = 1 / 3
        j = abs(u)**2 - abs(v)**2
        du, dv = _rhs(np.stack((u, v)), m, lam, h)
        np.testing.assert_allclose(1j * (du + 1j * u),
                                   m * v - (abs(v)**2 + lam * j) * u,
                                   rtol=0, atol=1e-10)
        np.testing.assert_allclose(1j * (dv + 2j * v),
                                   m * u - (abs(u)**2 - lam * j) * v,
                                   rtol=0, atol=1e-10)

    def test_detector_and_full_period_moment(self):
        x = np.array([-1., -0.5, 0., 0.5])
        fields = np.array([[2, 0, 1, 0], [0, 0, 1j, 1]], complex)
        rate = np.zeros_like(fields)
        # The port has both a changing magnitude and a rotating phase.
        rate[:, 2] = (0.25 - 0.75j) * fields[:, 2]
        obs = _read(fields, rate, x, 0.5, 0.5)
        self.assertAlmostEqual(obs["amplitude"], np.sqrt(2))
        self.assertAlmostEqual(obs["y"], 0.75 / 0.5)
        self.assertAlmostEqual(obs["charge"], 0.5 * (4 + 2 + 1))
        self.assertAlmostEqual(obs["X"], (-4 + 0.5) / (4 + 2 + 1))

        fields[1, 2] = -fields[0, 2]
        lost = _read(fields, rate, x, 0.5, 0.5)
        self.assertEqual(lost["amplitude"], 0)
        self.assertTrue(np.isnan(lost["y"]))

    def test_unswitched_calibration(self):
        # Extending the supplied pre-switch solution checks the full trace.
        a = 0.8
        readings = solve(a, 2., 0., 1 / 3, 32, 32)
        self.assertEqual(set(readings), {"X", "y", "charge", "amplitude"})
        for series in readings.values():
            self.assertEqual(series.shape, (65,))
        np.testing.assert_allclose(readings["amplitude"],
                                   2 * np.sin(a) / np.cos(a / 2),
                                   rtol=0, atol=1e-8)
        np.testing.assert_allclose(readings["y"], 1., rtol=0, atol=1e-8)
        np.testing.assert_allclose(readings["charge"], readings["charge"][0],
                                   rtol=0, atol=1e-8)
        np.testing.assert_allclose(readings["X"], 0., rtol=0, atol=1e-8)


if __name__ == "__main__":
    unittest.main()
