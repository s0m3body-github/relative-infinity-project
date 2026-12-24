import unittest
from fractions import Fraction as F
import numpy as np


class PairAffinity(unittest.TestCase):
    def test_exact_coulomb_ground_product_and_orthogonal_orbitals(self):
        from .pair_affinity import element, pair_product

        s = (F(1), F(1), F(0))
        n, h = element(s, s)
        self.assertEqual(h / n, -F(3, 8))
        self.assertEqual(pair_product(2, 3), 0)

    def test_zero_matrix_moves_no_bound(self):
        from .pair_affinity import bound, calibration

        cal = calibration(8)
        self.assertLess(cal["energy"], -0.525)
        self.assertFalse(bound(np.zeros((2, 2)), cal, 0)["excluded"])
