"""One common third-shell scale, no independent rescaling by target."""

import unittest
import numpy as np
from . import packet_threshold as pt


class Scale(unittest.TestCase):
    def test_price_an_unseen_optimum(self):
        # The first column by itself needs s=2. The second cuts that to 1.
        t = pt.threshold(
            ["min", "max"],
            np.array([[-2.0, -1.0], [2.5, 2.5]]),
            np.array([1.0, -1.0]),
            [0],
        )
        self.assertAlmostEqual(t["estimate"], 1.0)
        self.assertEqual(len(t["trial"]), 1)
        self.assertEqual(t["trial"][0][0], 1)
        self.assertGreater(t["iterations"], 1)
