"""All integer f sizes from zero through ten on both sets of s,p,d radial functions."""

import unittest
from . import bridge_ladder as a


class Ladder(unittest.TestCase):
    def test_list(self):
        for k, r in [("L", (10, 11, 8)), ("B", (13, 14, 11))]:
            self.assertEqual(
                sorted([i for h, i in a.plan() if h == k] + [0, 4, 7]), list(range(11))
            )
            for i in range(1, 11):
                self.assertEqual(a.config(k, i).counts, r + (i,))
