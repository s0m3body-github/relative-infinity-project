import unittest
import numpy as np
from quantum.electron_current.collision_light import radial, scattering


class MatrixPair(unittest.TestCase):
    def test_outgoing_green_matches_direct_mixed_collision_and_legacy_diagonal(self):
        from .pair_matrix import change

        grid = radial.mesh(40, 2, 6)
        atom = radial.target(grid, (4, 3, 2), 22, 1.0, bound_shell=3)
        for j, ids in [(0, (1, 2)), (1, (4, 5)), (2, (7,))]:
            n = len(ids)
            args = dict(direct_exchange=True)
            out = scattering.partial(grid, atom, 54.4, j, pair_modes=ids, **args)
            k = np.full((n, n), 0.19)
            np.fill_diagonal(k, np.linspace(-0.11, 0.16, n))
            test = scattering.partial(
                grid, atom, 54.4, j, pair_modes=ids, pair_matrices=(k, -k), **args
            )
            for s, ks in enumerate((k, -k)):
                r = out["pair_response"][s]
                np.testing.assert_allclose(r["green"], r["green"].T, rtol=0, atol=1e-10)
                value = out["S"][s] + change(r, ks)
                np.testing.assert_allclose(value, test["S"][s], atol=1e-9, rtol=0)
                value[0] += 1
                self.assertAlmostEqual(np.vdot(value, value).real, 1.0, places=7)
            k = np.zeros((n, n))
            k[0, 0] = 0.125
            old = scattering.partial(
                grid, atom, 54.4, j, excited_pair=(ids[0], 0.125, 0.125), **args
            )
            for s, r in enumerate(out["pair_response"]):
                np.testing.assert_allclose(
                    out["S"][s] + change(r, k), old["S"][s], rtol=0, atol=1e-9
                )
