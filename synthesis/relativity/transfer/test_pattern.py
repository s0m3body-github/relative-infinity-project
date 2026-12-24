import unittest
from unittest.mock import patch
import numpy as np
from . import pattern as p


class Retardation(unittest.TestCase):
    def test_quadrature(self):
        x, w, P = p.rule(32)
        for k in range(10):
            np.testing.assert_allclose(P @ x**k, x ** (k + 1) / (k + 1), atol=2e-13)
        for v in [6.0, 9.0, 15.0, 20.0]:
            self.assertAlmostEqual(p.omega("gr", v), v**-1.5)
            self.assertAlmostEqual(p.omega("alternating", v), p.omega("gr", v))

    def test_flat(self):
        b = np.array([0.0, 1.0, 10.0, 46.0])
        # The older "flat" option still has a nonuniform clock. Set both factors to one.
        with patch.object(p.d, "local", return_value=(1.0, 1.0, 0.0, 0.0)):
            phi, time = p.exterior(b, 48, "empty", 128)
        np.testing.assert_allclose(phi, np.arcsin(b / 48), atol=1.0e-10)
        np.testing.assert_allclose(time, 48 - np.sqrt(48**2 - b**2), atol=1.0e-10)

    def test_transfer(self):
        for law in ["gr", "exp", "alternating", "harmonic"]:
            s = p.segments(law, 64)
            b, w = p.r.brightness(law, 64)
            np.testing.assert_allclose(s["b"], b)
            np.testing.assert_allclose(s["mono"], w, atol=1.0e-9)
            x = p.harmonic(s, p.omega(law, 8), True)
            np.testing.assert_allclose(
                p.harmonic(s, -p.omega(law, 8), True), x.conj(), atol=1e-12
            )
            self.assertTrue(np.all(abs(x) <= w + 1e-9))
            self.assertLess(
                float(
                    np.max(abs(p.harmonic(s, 0.0, True) - p.harmonic(s, 0.0, False)))
                ),
                1.0e-12,
            )
        self.assertRaises(ValueError, p.reduce, [])
