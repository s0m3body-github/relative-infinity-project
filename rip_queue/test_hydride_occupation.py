import unittest

from .hydride_occupation import limit, trial


class HydrideOccupation(unittest.TestCase):
    def test_exact_uncorrelated_hydrogen_product(self):
        e, projection = trial(1.0, 1.0, 0.0)
        self.assertAlmostEqual(e, -3 / 8, places=12)
        self.assertAlmostEqual(projection, 1.0, places=12)

    def test_zero_allowed_shift_forbids_positive_cost(self):
        self.assertEqual(limit(0.0)["upper_hartree"], 0.0)
