"""Numerical controls for the laptop-independent experiment batch."""

from itertools import product
import unittest
import numpy as np


class SuspensionTests(unittest.TestCase):
    def test_intermediate_lunar_displacements(self):
        from rip_queue.lunar_alternatives import displaced

        c = np.array([[4.0, 1.0], [1.0, 2.0]])
        for k, r in [(17, 0.5), (24, 0.5), (25, 1.5), (32, 1.5)]:
            v = displaced(np.zeros(2), c, k, intermediate=True)
            self.assertAlmostEqual(v @ np.linalg.solve(c, v), r * r)

    def test_two_site_swap_accounts_for_both_middle_edges(self):
        from rip_queue.shadow_relaxation import defect_change

        for seq in product((0, 1), repeat=6):

            def bonds(s):
                return sum(x == s[(i + 1) % 6] for i, x in enumerate(s))

            for i in range(6):
                b = list(seq)
                j = (i + 2) % 6
                b[i], b[j] = b[j], b[i]
                self.assertEqual(
                    bonds(b) - bonds(seq),
                    defect_change(seq[i - 1], seq[i], seq[j], seq[(j + 1) % 6]),
                )

    def test_clock_mixture_uses_one_probability_vector(self):
        from rip_queue.clock_kernel_bank import best

        values = np.array([[3.0, 0.0], [0.0, 3.0]])
        r = best(values, np.arange(2))
        np.testing.assert_allclose(r["weights"], [0.5, 0.5])
        self.assertAlmostEqual(r["maximum_pull"], 1.5)

    def test_surface_contact_preserves_norm_reverses_and_leaves_dark_channels(self):
        from rip_queue.surface_exchange import changed

        col = [
            [0, 1, [0.1, 0.2], [0.4, 0.2], 0.03],
            [1, 1, [0.2, 0.3], [0.2, 0.4], 0.02],
            [2, 0, [0.4, -0.1], [0.3, 0.5], 0.01],
            [2, 2, [-0.6, 0.7], [-0.2, 0.6], 0.07],
        ]
        for kind in ("phase", "differential", "lower", "upper", "real", "imaginary"):
            f = changed(col, 1, kind, 0.39, -1)
            back = changed(f, 1, kind, -0.39, -1)
            np.testing.assert_equal(f[:2], col[:2])
            for spin in (2, 3):
                x = np.array([complex(*r[spin]) for r in col])
                y = np.array([complex(*r[spin]) for r in f])
                self.assertAlmostEqual(np.linalg.norm(x), np.linalg.norm(y))
                np.testing.assert_allclose([complex(*r[spin]) for r in back], x)
            self.assertEqual([r[4] for r in col], [r[4] for r in f])
