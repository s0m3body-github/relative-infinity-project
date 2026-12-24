"""Exact checks for occupation-dependent controller comparisons."""

import unittest
from fractions import Fraction as Q

from gravity.quantum_exchange.triangle.oscillator import bounds as b
from gravity.quantum_exchange.triangle.registers import loop_overlap


class ControllerBounds(unittest.TestCase):
    def test_packet_variance_and_flux_overlap(self):
        for w in (1, 2, 7, 24, 128):
            weights = [max(w - abs(k), 0) for k in range(-w, w + 1)]
            z = sum(v * v for v in weights)
            self.assertEqual(
                b.variance(w),
                Q(sum(k * k * v * v for k, v in zip(range(-w, w + 1), weights)), z),
            )
            wide = b.circulation_overlap(w, w)
            narrow = b.circulation_overlap(10**8, w)
            self.assertLess(abs(narrow[0] - loop_overlap(w)), Q(1, 10**7))
            self.assertLessEqual(wide[1] - wide[0], Q(1, 10**13))
        self.assertLess(b.circulation_overlap(128, 128)[1], Q(95, 100))
        self.assertGreater(loop_overlap(128), Q(999, 1000))

    def test_boundary_remainder_and_sufficient_mean(self):
        for n, w, t in ((24, 24, 1400), (576, 24, 1400), (128, 128, 200)):
            steps, upper = b.padding(n, w, t)
            sq = Q(16)
            for d in range(1, steps + 1):
                prev = sq
                sq *= (b.TIME_UNIT * t / d) ** 2 * Q(n + w - 1 + d, n)
            self.assertGreater(prev, Q(1, 10**16))
            self.assertLessEqual(sq, upper**2)
            self.assertLessEqual(upper, Q(1, 10**8))
        self.assertLess(b.contrast_error(524288, 24, 1400), Q(1, 100))
        self.assertLess(b.coherent_error(131072, 1400), Q(1, 100))
