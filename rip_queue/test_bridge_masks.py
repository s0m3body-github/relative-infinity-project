"""Partial-wave switches only change an angular detector quadratically."""

import unittest
import numpy as np
from . import bridge_masks as m


class Masks(unittest.TestCase):
    def test_interactions(self):
        def test(mask):
            a = m.active(mask)
            return np.array([3 + sum(a) + int(6 in a and 8 in a) * 7, 1])

        result = m.interpolate({s: test(s) for s in m.SAMPLES})
        np.testing.assert_array_equal(result, [test(s) for s in range(64)])
        self.assertEqual(len(m.SAMPLES), 22)
        self.assertEqual(m.active(4), [6])
        with self.assertRaises(ValueError):
            m.active(64)
