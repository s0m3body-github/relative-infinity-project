import unittest
import numpy as np
from . import modes as m


class TestImage(unittest.TestCase):
    def test_positive_and_transform(self):
        for d, alpha, q, beta in m.GRID:
            self.assertLessEqual(d + q, 1.00000000001)
        phi = np.arange(1024) * 2 * np.pi / 1024
        rho = np.array([0.0, 0.005, 0.9, 4.0, 8.0, 12.0])
        psi = 0.64
        params = (0.35, 45, 0.60, 112.5)
        image = (
            1
            + 0.35 * np.cos(phi - np.pi / 4)
            + 0.60 * np.cos(2 * (phi - np.deg2rad(112.5)))
        )
        exact = np.mean(image * np.exp(-1j * np.outer(rho, np.cos(phi - psi))), axis=1)
        from scipy.special import jv

        z = m.visibility(m.components(*(jv(k, rho) for k in range(3)), psi), params)
        np.testing.assert_allclose(z, exact, atol=2e-13)
        self.assertAlmostEqual(z[0], 1.0)

    def test_power(self):
        y = m.r.archive(m.r.TRAIN)
        rng = np.random.default_rng(411)
        x = m.components(*rng.normal(size=(4, len(y.z))))
        p = m.powers(y, x)
        for j in [0, 1, len(m.GRID) // 2, -1]:
            v = m.visibility(x, m.GRID[j])
            np.testing.assert_allclose(p[j], y.mean(abs(v) ** 2), atol=1e-12)
        self.assertRaises(ValueError, m.reduce, [])

    def test_circular(self):
        y = m.r.archive(m.r.TRAIN)
        lib = m.basis("gr", 32)
        a = m.design(y, 5.0, 1, lib)
        k = m.t.design(y, 5.0, 1, (lib[0], lib[1][:2]))
        np.testing.assert_allclose(
            m.visibility(a[:, 4], (0.70, 45, 0, 0)), m.t.predict(k, 4, 10), atol=2e-14
        )
