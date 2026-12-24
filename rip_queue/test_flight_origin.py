"""Which variation is necessary for the new central result?"""

import unittest
import numpy as np
from . import flight_origin as fo


class Origin(unittest.TestCase):
    def test_selection(self):
        v = fo.groups()
        self.assertEqual(v["spread"], (0, 5, 6, 7))
        self.assertEqual(v["release"], (0, 1, 2, 3, 4))
        for k in range(1, 8):
            self.assertEqual(v[fo.fm.FAMILIES[k]], (0, k))

    def test_effects(self):
        ids = np.array([0, 105, 601])
        a = np.array(
            [[[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]], [[7.0, 8.0, 9.0], [10.0, 11.0, 12.0]]]
        )
        mix = [(105, 0.25), (fo.fs.STRIDE, 0.75)]
        np.testing.assert_array_equal(fo.pool(mix, ids[:2], a), [6.25, 7.25, 8.25])
        np.testing.assert_array_equal(
            fo.pool(mix, ids[:2], a, keep=()), [1.75, 2.75, 3.75]
        )
