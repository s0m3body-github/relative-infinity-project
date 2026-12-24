import math
import unittest
from .cloud_contact import separations, strengths


class CloudContact(unittest.TestCase):
    def test_quadrature_weights_are_positive_and_integrate_hydrogen_radial_moments(
        self,
    ):
        for law, degree in [("mean", 1), ("cloud2", 3), ("cloud3", 5)]:
            nodes = separations(law)
            self.assertTrue(all(r > 0 and w > 0 for r, w in nodes))
            for k in range(degree + 1):
                self.assertAlmostEqual(
                    sum(w * r**k for r, w in nodes),
                    math.factorial(k + 2) / 2 ** (k + 1),
                )

    def test_transit_and_fixed_encounters_share_the_training_at_100_ev(self):
        self.assertEqual(strengths(0.35, 100), (0.35, 0.35))
        self.assertAlmostEqual(strengths(0.35, 25)[1], 0.7)
