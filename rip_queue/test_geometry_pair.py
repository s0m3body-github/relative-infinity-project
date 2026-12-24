"""A simpler physical proposal allows fixed paths and one second distance law."""

import unittest
import numpy as np
from . import geometry_pair as g


class Pair(unittest.TestCase):
    def test_select(self):
        stride = g.ga.pr.STRIDE
        ids = np.array(
            [
                0,
                39072,
                stride + 39072,
                3 * stride + 18306,
                4 * stride + 26865,
                4 * stride + 39072,
            ]
        )
        np.testing.assert_array_equal(
            g.pick(ids, [4]), [True, True, False, False, False, True]
        )
        self.assertEqual(len(g.groups()), 14)
        self.assertEqual(g.groups()["adjacent"], [11, 12])
