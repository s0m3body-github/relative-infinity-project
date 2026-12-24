"""Full sibling controls from the same amplitudes as the angular screen."""

import unittest
from . import geometry_controls as g


class Controls(unittest.TestCase):
    def test_orders(self):
        cols = g.columns()
        self.assertEqual(len(cols), 164)
        self.assertEqual(len(set(t[:3] for t in cols)), 164)
        self.assertEqual(
            [sum(t[0] == e for t in cols) for e in (100, 50, 54)], [76, 56, 0]
        )
        self.assertEqual(sum(t[1] == 12 for t in cols), 10)
        self.assertEqual(len(g.pr.columns() + cols), 570)
