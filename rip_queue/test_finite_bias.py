"""Distance outside the range allowed by the two radial measures."""

import unittest
from . import finite_bias as fb


class Branches(unittest.TestCase):
    def test_fraction_required_by_an_unbalanced_pair(self):
        old = [(0, -0.5), (0, 0.5), (0, 0.0)]
        # The largest area share is 90%. Split the 20% pair into 10% at
        # that share and 10% exclusively long. The 80% center is exempt.
        self.assertAlmostEqual(fb.cost(old, [0.01, 0.19, 0.8]), 0.1)
        self.assertAlmostEqual(fb.cost(old, [0.05, 0.15, 0.8]), 0.0)
        self.assertAlmostEqual(fb.cost(old, [0.16, 0.04, 0.8]), 0.12)
        self.assertAlmostEqual(fb.cost(old, [0.16, 0.04, 0.8], "long"), 0.0)
        self.assertAlmostEqual(fb.cost(old, [0.01, 0.19, 0.8], "short"), 0.0)
