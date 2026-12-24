"""One physical carrier can encounter several possible energy splits."""

import unittest
import numpy as np
from . import coherence_pool as q


class Pool(unittest.TestCase):
    def test_strip(self):
        names = np.array([5, 17])
        x = np.arange(5 * 8 * 2 * 3 * 2).reshape(5, 8, 2, 3, 2)
        ids, y = q.combine(names, x, [0, 1, 2, 3])
        self.assertEqual(len(ids), 2 * (1 + 4 * 6))
        self.assertTrue(np.all(np.diff(ids) > 0))
        np.testing.assert_array_equal(y[:2], x[0, 0])
        np.testing.assert_array_equal(y[-2:], x[3, 7])
        r, z = q.unpack(ids[-1])
        self.assertEqual(r, 0.9999)
        self.assertEqual(z, 7 * q.cs.STEP + 17)
        with self.assertRaises(ValueError):
            q.combine(names, x, [4])
