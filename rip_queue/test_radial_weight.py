"""Path mass bounds and comparison sets."""

import unittest
import numpy as np
from . import radial_weight as w


class Weight(unittest.TestCase):
    def test_direction(self):
        a = w.direction("gap", 30)
        self.assertEqual(a[12], 1)
        self.assertEqual(a[13], -1)
        self.assertEqual(np.count_nonzero(a), 2)
        np.testing.assert_array_equal(
            a, w.direction("short", 30) - w.direction("long", 30)
        )
        with self.assertRaises(ValueError):
            w.direction("bad", 30)
