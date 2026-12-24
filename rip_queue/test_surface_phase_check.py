import unittest
import numpy as np
from .surface_phase_check import cover


class PhaseCover(unittest.TestCase):
    def test_keeps_a_narrow_solution_between_sampled_degrees(self):
        # The maximum lies halfway between two half-degree samples.
        a = np.deg2rad(0.25)
        coeff = np.array([[-1 + 1e-7, np.cos(a), np.sin(a), 0, 0]])
        self.assertFalse(cover(coeff, np.ones(1))["excluded"])

    def test_incompatible_bands_exclude_every_phase_including_the_endpoints(self):
        # Both rows must be nonnegative but their sum is strictly negative.
        coeff = np.array([[-0.001, 0, 0, 0.1, 0.2], [0.0, 0, 0, -0.1, -0.2]])
        self.assertTrue(cover(coeff, np.array([1.7, 1.7]))["excluded"])
