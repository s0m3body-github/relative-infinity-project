"""Independent probability and time evolution checks in the waveform environment."""

import unittest

import numpy as np
from scipy.linalg import expm
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

from gravity.quantum_exchange.triangle.full_controller.dynamics import Circuit, J
from .relational import onset_ratio, reference_moves, contrast_bound
from .study import switch_generator, switch_records, driven_switch, pulse_links


class TriggerEvolution(unittest.TestCase):
    def test_explicit_four_register_edges_equal_the_original_circuit(self):
        c = Circuit(2)
        cap = 2 * c.n
        states = list(zip(c.site, c.a, c.b, 2 * cap - c.a - c.b))
        index = {s: k for k, s in enumerate(states)}
        expected = c.matrix.toarray() * c.radius
        lifted = np.diag(expected.diagonal())
        for k, s in enumerate(states):
            for counter in (False, True):
                for target in reference_moves(s, cap, counter=counter):
                    lifted[index[target], k] += J
        np.testing.assert_allclose(lifted, expected, atol=1e-15)

    def test_unread_program_is_the_dephased_product_even_with_a_live_switch(self):
        c = Circuit(2)
        d = 4 * c.n + 4
        propagate = expm(-13j * switch_generator(c, J).toarray())[:, : len(c.a)]
        partial = []
        for label in range(d):
            packet = c.packet(np.pi / 2, "locked", 2 * np.pi * label / d)
            partial.append(abs(propagate @ packet) ** 2)
        psi = c.packet(np.pi / 2, "locked")
        untagged = sum(
            abs(propagate @ (psi * (c.a + c.b == q))) ** 2 for q in range(4 * c.n + 1)
        )
        np.testing.assert_allclose(np.mean(partial, axis=0), untagged, atol=1e-15)
        self.assertGreater(np.max(abs(partial[0] - partial[d // 4])), 1e-6)
        # Ignoring the label does not project onto the single original sector.
        fixed = abs(propagate @ c.packet(np.pi / 2, "fixed")) ** 2
        self.assertGreater(np.max(abs(fixed - untagged)), 1e-3)

    def test_open_and_armed_onsets_share_one_destination_ratio(self):
        c = Circuit(3)
        on = c.matrix * c.radius
        for quarter in (0, 1):
            psi = c.packet(np.pi / 2, "locked", common=(1 + quarter) * np.pi / 2)
            single = on @ psi
            expected = float(onset_ratio(3, "tagged", quarter))
            q2, q3 = (np.linalg.norm(single[c.site == s]) ** 2 for s in (2, 3))
            self.assertAlmostEqual(q3 / q2, expected)
            self.assertAlmostEqual(q2, J**2)
            for length, rate in ((1, J), (4, 3 * J)):
                h = switch_generator(c, rate, length)
                initial = np.tile(np.zeros_like(psi), length + 1)
                initial[: psi.size] = psi
                first = (h @ initial).reshape(length + 1, -1)
                self.assertEqual(np.linalg.norm(first[:, c.site != 1]), 0.0)
                second = (h @ (h @ initial)).reshape(length + 1, -1)
                q2, q3 = (np.linalg.norm(second[:, c.site == s]) ** 2 for s in (2, 3))
                self.assertAlmostEqual(q3 / q2, expected)
                self.assertAlmostEqual(q2 / (J**2 * rate**2 * length), 1.0)

    def test_free_pulse_and_interacting_bound(self):
        length = 128
        edges = pulse_links(length, J)
        clock = diags((edges, edges), (-1, 1))
        start = np.zeros(length + 1)
        start[0] = 1
        t = 37.0
        actual = expm_multiply(-1j * t * clock, start)
        self.assertAlmostEqual(abs(actual[0]), abs(np.cos(J * t)) ** length, places=12)
        c = Circuit(1)
        psi = c.packet(np.pi / 2, "locked")
        pulse = switch_records(c, psi, J, 200, 2, length=length)
        opened = c.evolve(psi, 2, 100)[::50]
        self.assertLess(
            np.max(abs((pulse[:, 2] - pulse[:, 1]) - (opened[:, 2] - opened[:, 1]))),
            float(contrast_bound(length)),
        )
        np.testing.assert_allclose(pulse[:, 4], 0, atol=4e-12)
        std = driven_switch([0, 100, 200], np.pi / 2, J, length=16)
        np.testing.assert_allclose(std[:, :3].sum(axis=1), 1, atol=3e-10)
