"""Independent limits for the retrospective checks."""

import unittest
import numpy as np
from . import review, field


class Review(unittest.TestCase):
    def test_exact_pulse(self):
        for q in (0.25, 1.0):
            for amp in (-0.05, 0.05):
                x = review.uniform("exp", q, amp)
                self.assertEqual(x.shape, (3, 769))
                for i, r in enumerate(field.SITES):
                    self.assertAlmostEqual(x[i, int((r - 5) * 64)], np.expm1(-amp / r))
                    self.assertEqual(x[i, 0], 0.0)
                    self.assertEqual(x[i, -1], 0.0)

    def test_reversed_brightness(self):
        signal = np.array([1 + 0.1j, -0.4 + 0.3j])
        obs = np.array([0.6 + 0.5j, 0.3 + 0.2j])
        self.assertAlmostEqual(
            review.mirror(obs, signal - obs),
            np.mean(abs(signal.conj() - obs) ** 2) ** 0.5,
        )

    def test_orientation(self):
        def shape(i, angle):
            return dict(profile=i, modulation=[0.7, angle])

        self.assertTrue(review.same_power(shape(1, 45), shape(1, 225)))
        self.assertFalse(review.same_power(shape(2, 45), shape(1, 225)))
        self.assertFalse(review.same_power(shape(1, 45), shape(1, 135)))
