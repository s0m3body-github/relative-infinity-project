import unittest
import numpy as np
from . import radial_extension as extension
from . import radial_phase as rp


class Extension(unittest.TestCase):
    def test_longer_basis_agrees_on_the_original_support(self):
        class Model:
            names = [
                (j, a, ell, s)
                for j in range(5)
                for a, ell in ((1, j), (2, j + 1), (2, j - 1))
                if ell >= 0
                for s in (0, 1)
            ]
            speed = np.array([[1.0, 0.9, 0.9, 0.9]])

        small = rp.profile(Model, 54.4, "sheet", "spin", rp.RADII[2])
        for law, radii in extension.DOMAINS:
            test = rp.profile(Model, 54.4, law, "spin", radii)
            if law == "sheet" and tuple(radii[:16]) == rp.RADII[2]:
                np.testing.assert_array_equal(small, test[:, :96])

    def test_angular_holdout_excludes_all_channels_at_one_angle(self):
        class Model:
            mask = np.ones(4, bool)
            row_angles = np.array([140, 90, 140, 10])

        self.assertEqual(
            extension.select(Model, "34-54.4", "back").tolist(),
            [False, True, False, True],
        )
        self.assertTrue(extension.select(Model, "34-54", "back").all())
        self.assertFalse(extension.select(Model, "36-54", "pair").any())
        self.assertFalse(extension.select(Model, "12-50", "all").any())
        self.assertFalse(extension.select(Model, "g2-54.4", "all").any())
