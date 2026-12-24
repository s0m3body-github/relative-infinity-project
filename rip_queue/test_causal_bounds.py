"""Both signs of a feasibility test, including the scale and a withheld column."""

import unittest
import numpy as np
from . import causal_bounds as cb


class Game(unittest.TestCase):
    def test_scale_and_pricing(self):
        a = np.array([[-2.0, -1.0, -0.7], [-2.0, 1.1, 1.0]])
        b = np.array([1.0, -1.0])
        t = cb.game(a, b, [0], np.array([True, False, True]))
        self.assertIn("trial", t)
        self.assertGreater(t["margin"], 0)
        self.assertNotIn(1, dict(t["trial"]))
        r = cb.game(a, b, [0], np.array([True, False, False]))
        self.assertLess(r["upper"], 0.0)
