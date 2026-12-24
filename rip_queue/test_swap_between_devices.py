import unittest
import numpy as np


class TransferCurrent(unittest.TestCase):
    def test_signed_correction_cancels_when_first_gate_sets_offset(self):
        from .swap_between_devices import half_period

        n = np.arange(1, 16)
        f = 0.019
        y = half_period("signed", 0.125, 0.013, f, n)
        ideal = half_period("signed", 0, 0.013, f, n)
        np.testing.assert_allclose(y - y[0], ideal - ideal[0], rtol=0, atol=1e-13)

    def test_two_clock_branches_recover_same_measured_period(self):
        from .swap_between_devices import bare_frequencies, half_period

        roots = bare_frequencies("current", 0.125, 0.014, 0.019)
        self.assertEqual(len(roots), 2)
        for f in roots:
            self.assertAlmostEqual(
                half_period("current", 0.125, 0.014, f, np.array([1]))[0], 0.5 / 0.019
            )
        self.assertEqual(bare_frequencies("current", 0.75, 0.013, 0.019), [])
