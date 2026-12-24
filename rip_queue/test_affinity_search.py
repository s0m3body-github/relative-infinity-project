import unittest
import numpy as np


class Symmetry(unittest.TestCase):
    def test_isolated_ground_singlet_is_protected_for_every_strength(self):
        from .matrix_search import COUPLING_CONTROLS, couplings

        rng = np.random.default_rng(42)
        for family, n in COUPLING_CONTROLS.items():
            p = rng.normal(size=(12, n)) * 10
            s = couplings(family, p, 0)
            if family == "bounded-node":
                self.assertLessEqual(
                    np.max(abs(np.linalg.eigvalsh(s[:, 0]))), 1.00000001e-6
                )
            else:
                np.testing.assert_array_equal(s[:, 0], 0)
            for j in range(3):
                k = couplings(family, p, j)
                np.testing.assert_array_equal(k, k.swapaxes(-1, -2))
