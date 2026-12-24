"""Match radial families including seven f functions and vary g only."""

import unittest
from . import bridge_g as g


class Angular(unittest.TestCase):
    def test_matched(self):
        self.assertEqual(set(g.plan()), {("A", 1), ("H", 1), ("H", 4)})
        for k, i in g.plan():
            self.assertEqual(
                g.config(k, i).counts,
                ((10, 11, 8) if k == "A" else (13, 14, 11)) + (7, i),
            )
        for key in [("A", 0), ("L", 1), ("H", 2)]:
            with self.assertRaises(ValueError):
                g.config(*key)
