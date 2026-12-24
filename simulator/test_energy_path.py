"""Analytic and exact witnesses for the delivered-energy update and budget."""

from fractions import Fraction as Q
import unittest
from unittest.mock import patch

from foundations.local_dynamics.budget_composition.study import (
    comparison,
    spectral_rate,
)
from gravity.quantum_exchange.triangle import registers
from simulator import energy_path, evidence


class DeliveredEnergy(unittest.TestCase):
    def test_quarter_turn_and_return_from_arbitrary_quadratures(self):
        prep = ([2, -1], [1, 3])
        state = energy_path.propagate(prep, Q(1, 8), 2, bits=43)
        # e^(-iπX/2) exchanges the sites and multiplies by -i.
        for i in range(2):
            want = Q(prep[0][1 - i] ** 2 + prep[1][1 - i] ** 2, 15)
            self.assertLessEqual(
                abs(state.probability(i) - want), state.observable_error
            )
        self.assertLessEqual(state.observable_error, Q(1, 2**43))
        self.assertEqual(
            energy_path.dimer_quadratures(Q(1, 4), 4 * 10**40 + 1),
            energy_path.dimer_quadratures(Q(1, 4), 1),
        )

    def test_diagonal_and_hopping_in_same_update(self):
        # H=[[3,4],[4,-3]] has eigenvalues ±5; at 1/20 of a cycle per energy unit U=-iH/5.
        state = energy_path.propagate(
            ([1, 0], [0, 0]), 1, Q(1, 20), diagonal=[3, -3], bonds=[4], bits=48
        )
        for i, want in enumerate((Q(9, 25), Q(16, 25))):
            self.assertLessEqual(
                abs(state.probability(i) - want), state.observable_error
            )
        no_field = energy_path.propagate(
            ([1, 0], [0, 0]), 1, 10**6, diagonal=[0, 0], bonds=[0]
        )
        self.assertEqual(no_field.probability(0), 1)

    def test_both_measurements_depend_on_delivered_energy(self):
        live = energy_path.propagate

        def off(preparation, unit, elapsed, **kwargs):
            return live(preparation, 0, elapsed, **kwargs)

        with patch.object(energy_path, "propagate", side_effect=off):
            self.assertEqual(evidence.swap_revival()["status"], "GAP")
            self.assertEqual(evidence.triangle_circulation()["status"], "GAP")
            self.assertEqual(registers.readout(200, 1, n=3)[0], 0)

    def test_joint_bound_and_saturation_are_separate(self):
        bad = comparison(3, 2, 3, Q(3, 2), 2, 3)
        self.assertTrue(bad["both_single_bounds"])
        self.assertFalse(bad["joint_bound"])
        self.assertEqual(bad["orthogonal_time"], Q(1, 3))
        self.assertTrue(comparison(3, 2, Q(3, 2), 1, 2, 3)["joint_bound"])
        self.assertEqual(spectral_rate(1) - spectral_rate(0), 1)
        self.assertEqual(spectral_rate(2) - spectral_rate(1), Q(1, 2))

    def test_invalid_preparation_and_energy_terms(self):
        for prep in (([0, 0], [0, 0]), ([1, 0], [0]), ([1], [0])):
            with self.assertRaises(ValueError):
                energy_path.propagate(prep, 1, 0)
        with self.assertRaises(ValueError):
            energy_path.propagate(([1, 0], [0, 0]), 1, 0, bonds=[1, 2])
        with self.assertRaises(TypeError):
            energy_path.propagate(([1, 0], [0, 0]), 0.1, 0)
