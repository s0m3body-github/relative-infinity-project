"""Match energy intervals, not a basis-specific orbital index."""

import unittest
import numpy as np
from . import transit_window as tw


class Windows(unittest.TestCase):
    def test_partition(self):
        e = np.array([0.08, 0.12, 0.199999, 0.2, 0.0, -0.5])
        np.testing.assert_array_equal(
            tw.inside(e, 0.1, 0.2), [False, True, True, False, False, False]
        )
        self.assertEqual(tw.ARGS[:2], [309, 188])
        self.assertAlmostEqual(tw.WEIGHT, 0.00457203830362)
