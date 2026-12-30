import unittest
import numpy as np
from . import tag


class Tag(unittest.TestCase):
    def test_pair(self):
        # Entries are (baseline, displayed, correction left alone, later).
        v = tag.pair((80, 15, True, 50), (30, 65, False, 32), .5)
        np.testing.assert_allclose(v, [20, 28, 10, 18, -1, 32.5, 27.5])
        self.assertIsNone(tag.pair((50, 15, True, 31), (70, 19, False, 40), .5))
        self.assertIsNone(tag.pair((30, 68, True, None), (70, 19, False, 40), .5))
        v = tag.pair((80, 15, None, 50), (30, 65, False, 32), .5)
        self.assertEqual(v[1], 28)
        self.assertTrue(np.all(np.isnan(v[4:])))

    def test_copy_and_anti_copy(self):
        rows = np.array([[10, 10, 0, 10, 0, 10, 0],
                         [10, 10, 0, 10, 0, 10, 0],
                         [0, -5, 0, -5, 0, 0, 0]], dtype=float)
        self.assertEqual(tag.estimate(rows, [3], 12, 1000)["shift"]["slope"], 10.)
        self.assertEqual(tag.estimate(-rows, [3], 12, 1000)["shift"]["slope"], 10.)
        rows[:, 1] *= -1
        self.assertEqual(tag.estimate(rows, [3], 12, 1000)["shift"]["slope"], -10.)

    def test_zero_spread(self):
        self.assertIsNone(tag.estimate(np.zeros((3, 7)), [3], 1, 1000)["shift"])
