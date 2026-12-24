import unittest

import numpy as np


class InteriorDetector(unittest.TestCase):
    def test_interpolation_both_spins_and_infinite_limit(self):
        from .interior_detector import factors

        h = np.array([0.2 + 0.3j, -0.3 + 0.1j])
        b = np.array([1.0, -0.52])
        z = factors(h, b, [0, 0.125, 1, np.inf])
        np.testing.assert_array_equal(z[0], [0, 0])
        np.testing.assert_allclose(z[1], (1 + h) * b / (8 + h * b))
        np.testing.assert_allclose(z[-1], 1 + 1 / h)
        np.testing.assert_array_equal(factors(h, [0, 0], [0, np.inf]), 0)

    def test_signed_detector_preserves_complex_interference(self):
        from .interior_detector import observables

        a = np.array([[[1, 2], [2j, 1], [1, 2j], [3j, 4]]], dtype=complex)
        values = observables(a, np.array([1, 0.8, 0.7, 0.7]))
        self.assertAlmostEqual(values["elastic"][0], 3.25)
        self.assertAlmostEqual(values["two_s"][0], 1.4)
        self.assertAlmostEqual(values["imag"][0] * values["two_p"][0], 0.7 * (0.75 - 6))
