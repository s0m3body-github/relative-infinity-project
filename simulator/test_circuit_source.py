"""Checks physical capacitor storage, source ambiguity and its loss on composition."""

import unittest
from fractions import Fraction as F

from gravity.quantum_exchange.coupler import study


class CircuitSource(unittest.TestCase):
    def test_closed_steps_balance_each_terminal_and_cut(self):
        for link in (F(0), F(1, 10), F(3, 2)):
            state = tuple(map(F, [0, 1, -1, 2]))
            for _ in range(8):
                after = study.pair_step(state, link, F(2, 7))
                data = study.boundary_record(state, after, link)
                self.assertEqual(-data["node_left"], data["left_terminal_out"])
                self.assertEqual(data["node_right"], data["right_terminal_in"])
                self.assertEqual(
                    data["capacitor"],
                    data["left_terminal_out"] - data["right_terminal_in"],
                )
                self.assertEqual(
                    data["mid_cut_left_out"], -data["node_left"] - data["capacitor"] / 2
                )
                self.assertEqual(data["mid_cut_left_out"], -data["mid_cut_right_out"])
                self.assertEqual(
                    study.bond_charge(after, link), study.bond_charge(state, link)
                )
                state = after

    def test_anharmonic_witness_and_curvature_constraints(self):
        state = tuple(map(F, (1, 0, 1, 0)))
        link = F(1, 3)
        self.assertEqual(study.nonlinear_charge_rate(state, link, F(1)), F(-1, 5))
        self.assertEqual(study.curvature_dimension(link, [(1, 1)]), 2)
        self.assertEqual(study.curvature_dimension(link, [(1, 1), (4, 1)]), 1)
        self.assertEqual(study.curvature_dimension(0, [(1, 1), (4, 1)]), 2)

    def test_general_path_and_disconnection(self):
        for n in (3, 4, 6):
            self.assertEqual(
                study.path_dimension(
                    list(range(1, n + 1)),
                    list(range(2, n + 2)),
                    [F(2, i + 3) for i in range(n - 1)],
                ),
                1,
            )
        self.assertEqual(study.path_dimension([1] * 4, [1] * 4, [2, 0, 1]), 4)

    def test_quantum_gaps_from_mode_energies(self):
        r = F(19, 20)
        gaps = study.doublet(r)
        self.assertEqual(gaps["exact_H_plus_B"], F(-341, 8000))
        self.assertEqual(gaps["projected_H_plus_B"], F(-14079, 320000))
        self.assertEqual(gaps["exact_H"] - gaps["projected_H"], (1 - r) ** 2 / 2)
        self.assertTrue(all(v == 0 for v in study.doublet(F(1)).values()))

    def test_quantized_branch_energy_in_the_two_bases(self):
        r = F(19, 20)
        gaps = study.doublet(r)
        for basis, squeeze in (("exact", r), ("projected", F(1))):
            # In the even mode one additional quantum has unit energy. In the
            # odd mode the momentum and flux variances scale reciprocally.
            odd_energy = (r**2 / squeeze + squeeze) / 2
            self.assertEqual(1 - odd_energy, gaps[basis + "_H"])
            self.assertEqual(1 - (2 - r**2) * odd_energy, gaps[basis + "_H_plus_B"])

    def test_finite_beat_phase_certificate(self):
        r = F(19, 20)
        self.assertLess(study.phase_bound(r, 20, 512), F(1, 200))
        self.assertEqual(
            study.phase_bound(r, 20, 256), 4 * study.phase_bound(r, 20, 512)
        )
        # Alternating-series enclosures of the two numerical eigenphases.
        n = 512

        def angles(w):
            x = F(10, n) * w
            lower = 2 * n * (x - x**3 / 3)
            return lower, lower + 2 * n * x**5 / 5

        lo, hi = angles(1)
        odd_lo, odd_hi = angles(r)
        exact = 20 * (1 - r)
        bound = study.phase_bound(r, 20, n)
        self.assertLessEqual(exact - bound, lo - odd_hi)
        self.assertLessEqual(hi - odd_lo, exact + bound)
        with self.assertRaises(ValueError):
            study.phase_bound(r, 20, 0)
