"""Closed exchange sources and finite-update obstructions, with rational arithmetic."""

import json
import unittest
from fractions import Fraction
from math import factorial
from pathlib import Path

from gravity.quantum_exchange import source_constraints as src


class SourceConstraintsTest(unittest.TestCase):
    def test_connected_paths_including_imaginary_source_entries(self):
        for diagonal, bonds in (
            ([3, 3], [2]),
            ([0, 0, 0], [-2, 1]),
            ([5, 5, 13, 19], [2, Fraction(1, 10000), 4]),
            ([4, -3, 0, 0, 7], [2, -1, 3, Fraction(-1, 3)]),
        ):
            with self.subTest(bonds=bonds):
                h = src.chain(diagonal, bonds)
                self.assertEqual(src.source_dimension(h), 2)
                self.assertEqual(src.source_dimension(h, 0), 1)

    def test_anomalous_target_requires_a_break(self):
        for eta in (0, Fraction(-1, 3), Fraction(1, 10**8)):
            h = src.chain([5, 5, 13, 19], [2, eta, 4])
            q = src.chain([5, 5, 13, 19], [4, eta, 4])
            self.assertEqual(src.source_dimension(h), 2 if eta else 4)
            self.assertEqual(src.commutator(h, q)[0][2], -2 * eta)

    def test_loosening_the_source_range_adds_a_conserved_source(self):
        h = src.chain([5, 5, 13], [2, 3])
        h2 = src.product(h, h)
        self.assertEqual(src.source_dimension(h, radius=2), 3)
        self.assertEqual(h2[0][2], 6)
        self.assertTrue(all(x == 0 for row in src.commutator(h, h2) for x in row))

    def test_scheduled_and_closed_steps(self):
        data = src.finite_events()
        self.assertEqual(
            data["ordered_bonds_energy_change_over_Estar"], Fraction(-48, 125)
        )
        self.assertEqual(data["midpoint_energy_change_over_Estar"], 0)
        self.assertEqual(data["midpoint_left_outgoing_over_Estar"], Fraction(4, 25))
        self.assertEqual(data["midpoint_right_outgoing_over_Estar"], Fraction(-4, 25))
        self.assertEqual(data["midpoint_end_to_end_amplitude"], Fraction(-1, 3))

    def test_refinement_against_independent_spectral_solution(self):
        # Eigenvalues 0, +/-sqrt(2). Cosine series at sqrt(2) alternates.
        terms = [Fraction((-2) ** k, factorial(2 * k)) for k in range(10)]
        cos_lo, cos_hi = sum(terms), sum(terms[:-1])
        lo, hi = (1 - cos_hi) ** 2 / 4, (1 - cos_lo) ** 2 / 4
        for steps in (1, 2, 8, 32):
            value, bound = src.endpoint_probability(steps)
            self.assertLessEqual(max(abs(value - lo), abs(value - hi)), bound)
        self.assertLess(bound, Fraction(1, 1000))

    def test_archive_reproduces(self):
        archive = Path(src.__file__).with_suffix(".json")
        self.assertEqual(src.report(), json.loads(archive.read_text()))
