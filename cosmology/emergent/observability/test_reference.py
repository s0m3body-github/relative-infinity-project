"""Critical limits of the hidden reference experiment."""
from fractions import Fraction as F
import unittest
import numpy as np
from . import bridge, local, reference as ref


class Reference(unittest.TestCase):
    def test_covariance(self):
        for j in range(1,8):
            c = bridge.coeff(2*j)
            other = bridge.coeff(-2*j)
            z = np.array([1,-1])
            np.testing.assert_allclose(other, z*c*(other[0]/c[0]), atol=1e-14)
            np.testing.assert_allclose(local.rotate_y(z*c), -z*local.rotate_y(c))

    def test_blind_independent(self):
        row = ref.law("independent", F(1,10))
        self.assertEqual(ref.exact(row), (F(9,10), F(9,10), F(82,100)))
        self.assertEqual(ref.exact(ref.law("independent", F(1,2))), (F(1,2),)*3)

    def test_fair_opposites_and_shared(self):
        self.assertEqual(ref.exact(ref.law("memory", F(1))), (F(1,2),1,0))
        self.assertEqual(ref.exact(ref.law("shared", F(1,2))), (F(1,2),1,1))

    def test_biased_orientations(self):
        # The best rule may use the test alone even under correlation.
        self.assertEqual(ref.exact(tuple(F(i,10) for i in [3,0,6,1])),
                         (F(9,10), F(9,10), F(4,10)))

    def test_distance_boundary(self):
        self.assertIsNone(ref.first(np.array([4.]), 4.))
        self.assertEqual(ref.first(np.array([4.,4.01]),4.), 2.125)

    def test_observation_only(self):
        raw = np.array([-.9, 1.1])
        self.assertEqual(ref.bits(raw, np.array([1.,-1.])).tolist(), [1,0])
        self.assertEqual(ref.bits(raw, np.array([-1.,1.])).tolist(), [0,1])
