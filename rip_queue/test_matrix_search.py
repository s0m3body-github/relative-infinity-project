import unittest
import numpy as np


class MatrixSearch(unittest.TestCase):
    def test_batch_solve_matches_direct_and_real_symmetric_couplings(self):
        from .matrix_search import sources, couplings, PARAMS

        rng = np.random.default_rng(42)
        for family, npar in PARAMS.items():
            par = rng.normal(size=(11, npar))
            for j, n in enumerate((2, 2, 1)):
                k = couplings(family, par, j)
                np.testing.assert_array_equal(k, k.swapaxes(-1, -2))
                g = rng.normal(size=(2, n, n)) + 1j * np.eye(n)
                g = g + g.transpose(0, 2, 1)
                x = rng.normal(size=(2, n)) + 1j * rng.normal(size=(2, n))
                expect = [
                    [
                        -np.linalg.solve(np.eye(n) + m[s] @ g[s], m[s] @ x[s])
                        for s in range(2)
                    ]
                    for m in k
                ]
                np.testing.assert_allclose(sources(k, g, x), expect, atol=1e-10, rtol=0)
