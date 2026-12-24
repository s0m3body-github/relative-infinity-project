import unittest

import numpy as np

from quantum.electron_current.collision_light import radial, scattering


class PairOccupation(unittest.TestCase):
    def test_only_the_singlet_s_wave_responds_and_flux_is_preserved(self):
        grid = radial.mesh(30, 2, 6)
        atom = radial.target(grid, (3, 2), 20, 1)
        for j in (0, 1):
            control = scattering.partial(grid, atom, 54.4, j, direct_exchange=True)
            active = scattering.partial(
                grid, atom, 54.4, j, direct_exchange=True, pair_1s_cost=1.0
            )
            np.testing.assert_array_equal(control["S"][1], active["S"][1])
            if j:
                np.testing.assert_array_equal(control["S"], active["S"])
            else:
                self.assertGreater(np.max(abs(control["S"][0] - active["S"][0])), 1e-4)
                row = active["S"][0].copy()
                row[0] += 1
                self.assertAlmostEqual(np.vdot(row, row).real, 1.0, places=7)

    def test_rank_one_coupling_reconstructs_an_unused_strength(self):
        from .pair_occupation import interpolate, response_pole

        grid = radial.mesh(30, 2, 6)
        atom = radial.target(grid, (3, 2), 20, 1)

        def solve(g):
            return scattering.partial(
                grid, atom, 54.4, 0, direct_exchange=True, pair_1s_cost=g
            )["S"][0]

        zero, one, two = (solve(g) for g in (0.0, 1.0, 2.0))
        pole = response_pole(zero, one, two)
        np.testing.assert_allclose(
            interpolate(zero, one, pole, 0.125), solve(0.125), rtol=0, atol=1e-9
        )
