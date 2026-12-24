"""Six responses give fifteen unordered pairs. Test each on identical observations."""

import unittest
from . import transit_pairs as a


class Pair(unittest.TestCase):
    def test_orders(self):
        names = list(a.groups(2))
        self.assertEqual(len(names), 15)
        self.assertEqual(len(set(names)), 15)
        self.assertTrue(all(i < j for i, j in names))
        self.assertEqual(len(a.nominal()[0]), 398)
