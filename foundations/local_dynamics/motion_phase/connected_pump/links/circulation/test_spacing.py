"""Check the rapid-drive resolution diagnostic against the frozen endpoints."""
import unittest
import numpy as np


class FastSpacing(unittest.TestCase):
    def test_recover_coarser_image_and_preserve_signed_difference(self):
        from . import spacing
        coarse = spacing.probe("2.5", 40, "half")
        self.assertAlmostEqual(coarse["image"]["prediction"], .7708563592, delta=2e-6)
        self.assertGreater(coarse["image"]["z"], 2.)
        self.assertGreater(abs(coarse["image"]["prediction"]-coarse["signed"]["prediction"]), 0.)

    def test_two_error_margin(self):
        from . import spacing
        self.assertGreater(spacing.margin("2.5", .74771), 0.)
        self.assertLess(spacing.margin("2.5", .77086), 0.)
        self.assertLess(spacing.margin("5", 1.00361), 0.)
        self.assertLess(spacing.margin("5", .1), 0.)

    def test_two_orders(self):
        from . import spacing
        self.assertAlmostEqual(spacing.extrapolate(1.16, 1.04, 40, 80), 1.)
        with self.assertRaises(ValueError):
            spacing.extrapolate(1., 1., 56, 56)
