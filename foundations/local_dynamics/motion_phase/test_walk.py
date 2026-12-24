"""Exact path phases and independent checks of the two readouts."""

import unittest
from fractions import Fraction as F
from itertools import product
from math import pi

import numpy as np

from .study import evolve, local_step, loop, probability, rotation


def path_amplitude(positions):
    previous_x = 0
    spin = 1
    amplitude = F(1, 8)  # six balanced mixers
    for step, x in enumerate(positions):
        displacement = x - previous_x
        assert abs(displacement) == 1
        new_spin = int(displacement != (-1) ** step)
        if (spin, new_spin) == (0, 1):
            amplitude = -amplitude
        previous_x, spin = x, new_spin
    return spin, amplitude


class WalkTests(unittest.TestCase):
    def test_equal_return_records_opposite_phases(self):
        self.assertEqual(path_amplitude((1, 2, 3, 2, 3, 2)), (0, -F(1, 8)))
        self.assertEqual(path_amplitude((1, 2, 3, 4, 3, 2)), (0, F(1, 8)))

    def test_sum_over_paths(self):
        counts = {}
        for steps in product((-1, 1), repeat=6):
            sites = np.cumsum(steps)
            spin, amp = path_amplitude(sites)
            key = (sites[-1], spin)
            counts[key] = counts.get(key, 0) + amp
        self.assertEqual(sum(a * a for a in counts.values()), 1)
        f = local_step(6, (0, 1))
        for key, v in counts.items():
            self.assertAlmostEqual(v, f[key])

    def test_balanced_loop_and_analysis_phase(self):
        for delta in (0, pi / 3, pi / 2, pi):
            np.testing.assert_allclose(loop(delta), rotation(delta / 2), atol=1e-14)
        rho = evolve(6, rotation(pi / 4))
        # Fig. 3 +x projected at +2 lattice sites, including the alternating shift.
        self.assertAlmostEqual(probability(rho, (1, 1))[len(rho) // 2 + 4], F(13, 64))
        self.assertAlmostEqual(probability(rho, (1, -1))[len(rho) // 2 + 4], F(5, 64))

    def test_echo_with_memory(self):
        for coin in (rotation(0), rotation(0.27), rotation(pi / 4)):
            p = probability(evolve(6, coin, reverse=True), None)
            self.assertAlmostEqual(p[len(p) // 2], 1)
