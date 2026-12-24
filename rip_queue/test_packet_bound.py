"""Small exact fractional programs for the conditional detector limits."""

import unittest
import numpy as np
from . import packet_bound as pb


class Bound(unittest.TestCase):
    def test_denominator_and_common_scale(self):
        # The second path can have mass at most s/2 <= 5/8.
        # Its displayed yield is 1, but it produces three counts per event.
        t = pb.optimum(
            ["load"],
            np.array([[0.0, -2.0]]),
            np.ones(1),
            np.array([[0.0, 1.0], [3.0, 3.0]]),
            1,
            [0],
        )
        self.assertAlmostEqual(t["estimate"], 5 / 6)
        self.assertAlmostEqual(t["scale"], 1.25)
        self.assertAlmostEqual(dict(t["trial"])[1], 0.625)

    def test_lower_end_with_active_calibration_floor(self):
        # The first path must have mass at least s/2 >= 3/8.
        t = pb.optimum(
            ["load"],
            np.array([[2.0, 0.0]]),
            -np.ones(1),
            np.array([[1.0, 1.0], [0.0, 1.0]]),
            -1,
            [0],
        )
        self.assertAlmostEqual(t["estimate"], 0.375)
        self.assertAlmostEqual(t["scale"], 0.75)
