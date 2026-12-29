import unittest

import numpy as np
from .archive import disjoint, pair_indices, signed, unsigned


class ArchiveChecks(unittest.TestCase):
    def test_equal_opposite(self):
        a = np.array([[2, 4], [3, 3], [3, 6]])
        np.testing.assert_array_equal(signed(a), [0, 3])
        np.testing.assert_array_equal(unsigned(a), [2, 3])

    def test_touching(self):
        self.assertFalse(disjoint(("city", 2, 5), ("city", 5, 9)))
        self.assertTrue(disjoint(("city", 2, 5), ("city", 6, 9)))
        self.assertTrue(disjoint(("one", 2, 5), ("two", 2, 5)))

    def test_no_cross_block(self):
        keys = [(2, 1, 0, 8), (2, 2, 0, 8), (2, 1, 1, 8), (2, 1, 0, 8)]
        self.assertEqual(pair_indices(keys), [(0, 3)])
        with self.assertRaises(ValueError):
            pair_indices(keys + [keys[0]])
