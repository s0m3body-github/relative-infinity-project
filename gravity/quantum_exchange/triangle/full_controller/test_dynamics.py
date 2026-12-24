"""Numerical cross-checks in the optional waveform environment."""

import unittest
from fractions import Fraction

import numpy as np
from scipy.linalg import expm

from gravity.quantum_exchange.triangle import registers
from .dynamics import Circuit, J, driven


class FullCircuit(unittest.TestCase):
    def test_independent_dense_exponential_and_energy_across_partitions(self):
        c = Circuit(2)
        for kind in ("fixed", "locked"):
            state = c.packet(np.pi / 2, kind)
            actual = c.evolve(state, Fraction(13, 3), 7)
            expected = (
                expm(-1j * float(Fraction(91, 3)) * c.radius * c.matrix.toarray())
                @ state
            )
            np.testing.assert_allclose(
                actual[-1], c.record(expected), atol=4e-12, rtol=0
            )
            np.testing.assert_allclose(actual[:, 7:].sum(axis=1), 0, atol=2e-12)
            np.testing.assert_allclose(actual[:, 2:7].sum(axis=1), 0, atol=2e-12)

    def test_resonant_sector_matches_original_finite_solver(self):
        n = 6
        circuit = Circuit(n, resonant=True, band=0)
        for sign in (-1, 0, 1):
            state = circuit.packet(sign * np.pi / 2, "fixed")
            p1, p2, p3 = circuit.evolve(state, 2, 50)[-1, :3]
            expected, error = registers.readout(100, sign, n=n)
            self.assertLess(abs((p3 - p2) - float(expected)), float(error) + 3e-12)

    def test_phase_changes_first_transition_at_fixed_register_marginals(self):
        c = Circuit(8)
        w = np.minimum(np.arange(17), 16 - np.arange(17))
        kappa = (w[:-2] @ w[2:]) / (w @ w)
        states = [
            c.packet(np.pi / 2, k, a)
            for k, a in (("fixed", 0), ("locked", 0), ("locked", np.pi / 2))
        ]
        target = np.bincount(c.a, abs(states[0]) ** 2)
        for state, curvature in zip(states, (2, 2 * (1 - kappa), 2 * (1 + kappa))):
            np.testing.assert_allclose(
                np.bincount(c.a, abs(state) ** 2), target, atol=1e-14
            )
            np.testing.assert_allclose(
                np.bincount(c.b, abs(state) ** 2), target, atol=1e-14
            )
            first = c.radius * (c.matrix @ state)
            self.assertAlmostEqual(
                np.linalg.norm(first[c.site == 3]) ** 2 / J**2, curvature
            )

    def test_independent_site_reference_reduces_to_published_contrast(self):
        from simulator.standard import triangle_contrast

        for sign in (-1, 0, 1):
            p = driven([0, 100.0, 200.0], sign * np.pi / 2, resonant=True)
            for t, row in zip((100, 200), p[1:]):
                self.assertAlmostEqual(
                    row[2] - row[1], triangle_contrast(t, sign), places=10
                )
