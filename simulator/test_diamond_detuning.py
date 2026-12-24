import unittest
from fractions import Fraction as Q

from foundations.local_dynamics.motion_phase.diamond.detuning.closure import (
    calibrated_params,
    population_bounds,
    rank_witness,
)
from foundations.local_dynamics.motion_phase.diamond.finite import intervals


class DetunedSpin(unittest.TestCase):
    def test_detuning_even_with_axial_splittings(self):
        def bands(offset):
            return intervals("1.2", ".33", "2.1", ".1", offset=offset, steps=6)

        for (lo, hi), (a, b) in zip(bands("-.7"), bands(".7")):
            self.assertLessEqual(max(a, lo), min(b, hi))
            self.assertLessEqual(hi - lo, Q(1, 10**8))

    def test_exact_detuned_bright_pair(self):
        # z=0 leaves just |0> and |B>. Drive 2 and detuning 3 give
        # splitting 5 and maximum transfer 16/25 at t=1/10 microsecond.
        for (lo, hi), p in zip(
            intervals(2, 0, 0, 0, offset=3, step=Q(1, 10), steps=2), [Q(16, 25), 0]
        ):
            self.assertLessEqual(lo, p)
            self.assertGreaterEqual(hi, p)

    def test_expansion_bound_and_observable_order(self):
        self.assertEqual(population_bounds(0, "0.8"), (0, 0))
        a, b = population_bounds(".15", ".8")
        self.assertLess(b, Q(1, 100))
        self.assertLess(a, Q(19, 100))
        p = calibrated_params()
        self.assertEqual(rank_witness(p, (-1, 0, 1), 24), 0)
        p[2] = ".15"
        self.assertEqual(rank_witness(p, (-1, 0, 1), 24), 101)
