import unittest

from numpy.polynomial import Polynomial

from .pair_occupation_detector import compatible, extrema


class PairDetector(unittest.TestCase):
    def test_interior_maximum_and_infinite_cost_endpoint(self):
        num, den = Polynomial([1, 2, -2]), Polynomial([1])
        self.assertEqual(extrema(num, den), [1.0, 1.5])
        self.assertTrue(compatible([Polynomial([-1, 1])]))
        self.assertFalse(compatible([Polynomial([-0.7, 1]), Polynomial([0.65, -1])]))
