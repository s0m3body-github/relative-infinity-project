import unittest
import numpy as np
from . import radial_reduction as reduction


class Reduction(unittest.TestCase):
    def test_training_targets_and_no_leakage_across_energies(self):
        class Fake:
            mask = np.ones(4, bool)
            row_angles = np.array([140, 90, 140, 10])

        self.assertFalse(reduction.include("12-50", "expanded"))
        self.assertTrue(reduction.include("g2-50", "expanded"))
        self.assertFalse(reduction.include("g2-50", "all"))
        self.assertFalse(reduction.include("g2-50", "angle-140"))
        self.assertTrue(reduction.select(Fake, "34-54", "angle-140").all())
        self.assertEqual(
            reduction.select(Fake, "36-54.4", "angle-140").tolist(),
            [False, True, False, True],
        )
        self.assertEqual(
            reduction.select(Fake, "36-54.4", "ends").tolist(),
            [False, True, False, False],
        )
        self.assertFalse(reduction.include("34-54", "pair"))
        self.assertFalse(reduction.include("36-54.4", "pair"))
