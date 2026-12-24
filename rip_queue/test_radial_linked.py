"""Linked 40° and 80° angular calibration with no symmetry assumption."""

import unittest
import numpy as np
from . import radial_linked as l


class Link(unittest.TestCase):
    def test_triangle(self):
        y = np.array([[5.0, -1.0, 2.0], [3.0, 5.0, -6.0]])
        for extra in range(3):
            lower = min(
                y[0, i] + y[1, j] for i in range(3) for j in range(3) if j <= i + extra
            )
            self.assertLessEqual(l.joint(y, extra), lower)
            self.assertAlmostEqual(l.joint(y, extra), lower)
        self.assertGreater(l.joint(y), l.joint(y, 1))

    def test_h4(self):
        y = l.study("H", 4)
        self.assertGreater(y["lower"], 0.00035)
        self.assertGreater(y["drop"], 0)
        self.assertLess(y["point_error"], 1e-10)
        self.assertGreater(y["zero_gap"], 0.2)
        self.assertLess(y["zero_gap"], 0.4)
