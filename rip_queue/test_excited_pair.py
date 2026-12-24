import unittest

import numpy as np

from quantum.electron_current.collision_light import radial, scattering

from .pair_occupation import interpolate, response_pole


class ExcitedPair(unittest.TestCase):
    def test_symmetric_and_antisymmetric_pairs_have_independent_single_poles(self):
        grid = radial.mesh(30, 2, 6)
        atom = radial.target(grid, (3, 2), 20, 1.0)
        for k in (1, 3):
            j = atom[k].l

            def values(s, t):
                return scattering.partial(
                    grid, atom, 54.4, j, direct_exchange=True, excited_pair=(k, s, t)
                )["S"]

            zero, one, two, check = (
                values(0, 0),
                values(1, 1),
                values(2, 2),
                values(0.125, -0.125),
            )
            np.testing.assert_array_equal(values(1, 0)[1], zero[1])
            np.testing.assert_array_equal(values(0, 1)[0], zero[0])
            for i, g in enumerate((0.125, -0.125)):
                p = response_pole(zero[i], one[i], two[i])
                np.testing.assert_allclose(
                    interpolate(zero[i], one[i], p, g), check[i], rtol=0, atol=1e-8
                )
                out = check[i].copy()
                out[0] += 1
                self.assertAlmostEqual(np.vdot(out, out).real, 1.0, places=7)

    def test_slow_transfer_equivalent_to_stationary_shift(self):
        from .pair_transfer import effective_slope

        e, d, s = 1.5, -0.375, 0.73
        a = 1 / s**2 - 1
        self.assertAlmostEqual(
            1 / (e - d - a * effective_slope("transfer", d, e)), s * s / (e - d)
        )
