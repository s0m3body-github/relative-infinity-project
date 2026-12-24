import unittest
import numpy as np


class InteriorInterval(unittest.TestCase):
    def test_curved_response_stays_inside_bound_near_resonance(self):
        from .interior_intervals import disk

        h = np.array([0.301 - 0.04j, 0.41 + 0.003j])
        b = np.array([-2.2, -1.3])
        for lo, hi in [(0, 0.25), (0.25, 0.55), (0.55, 0.9), (0.9, 1)]:
            center, radius = disk(h, b, lo, hi)
            for x in np.linspace(lo, hi, 151):
                actual = b * (1 + h) * x / (1 + (b * h - 1) * x)
                self.assertTrue(np.all(abs(actual - center) <= radius + 1e-12))
