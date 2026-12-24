"""Off-energy flight and frozen-background counterfactuals."""

import unittest
import numpy as np
from . import resolved_phase as ph


class Phase(unittest.TestCase):
    def test_select(self):
        w = dict(
            labels=np.array([[0, 1], [1, 1], [2, 0], [2, 2], [3, 1]]),
            visible=np.array([0, 1, 2]),
        )
        a = np.array([ph.pick(w, k) for k in ("ground", "second", "other")])
        np.testing.assert_array_equal(a.sum(axis=0), np.ones(5))
        np.testing.assert_array_equal(a[1], [0, 1, 1, 1, 0])
        with self.assertRaises(ValueError):
            ph.pick(w, "unknown")
