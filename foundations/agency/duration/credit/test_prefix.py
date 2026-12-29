"""The index of a missed single-interval trial matters to the reconstruction."""

import unittest

from . import prefix


class PrefixTest(unittest.TestCase):
    def test_gap_censors_the_entire_suffix(self):
        indices = {1: 1, 2: 3, 4: 1, 5: 3, 7: 3}
        self.assertEqual(prefix.before_gap(indices), (1, True))
        self.assertEqual(prefix.before_gap({2: 3, 3: 1}), (0, True))
        self.assertEqual(prefix.before_gap({3: 3, 2: 2, 1: 3}), (2, False))

    def test_nonpositive_indices_fail(self):
        with self.assertRaises(ValueError):
            prefix.before_gap({0: 1, 1: 3})

    def test_shape_does_not_depend_on_list_order(self):
        templates = prefix.nominal()
        self.assertEqual(len(templates), 18)
        self.assertEqual(
            tuple(round(z, 5) for z in templates[2, (0, 1, 2)]), (0.8, 1.2, 1.6)
        )
        self.assertEqual(
            tuple(round(z, 5) for z in templates[2, (2, 1, 0)]), (1.6, 1.2, 0.8)
        )
