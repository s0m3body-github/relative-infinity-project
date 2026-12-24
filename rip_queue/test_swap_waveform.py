import unittest
import numpy as np
from .swap_capacity import advance


class SwapWaveform(unittest.TestCase):
    def test_signed_clock_first_variation_is_an_observation_harmonic(self):
        from .swap_waveform import harmonics

        t = np.linspace(-2, 10, 53)
        for v in (0.23, 0.66, 1.0):
            k = 1e-5

            def slope(h):
                return (np.cos(advance(t, v, "signed", h)) - np.cos(t)) / h

            difference = 2 * slope(k) - slope(2 * k)
            a, b = harmonics(t, v).T
            np.testing.assert_allclose(difference, a - b / 2, atol=2e-8)
