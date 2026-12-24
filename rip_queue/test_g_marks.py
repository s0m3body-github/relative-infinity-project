"""Reproduce the 54.4 eV 3s total from native PDF points."""

import unittest
from . import g_marks as g


class Marks(unittest.TestCase):
    def test_native(self):
        r = g.native()
        self.assertEqual(r["center"], 704.806)
        self.assertEqual(r["tip"], 706.147)
        self.assertEqual(r["stroke"], 0.373)
        self.assertAlmostEqual(r["edge"], 0.04250, 4)
        self.assertAlmostEqual(g.edge() - r["edge"], 0.00001210167271168, 13)
        # Four vertical positions and the two ticks can each round half of 1/256 pt.
        self.assertLess(abs(r["edge"] - g.edge()), 6 * r["rate"] / 512)
        self.assertLess(g.needed(r, 1.25 * r["edge"] + 0.001), 0.1865)
        self.assertGreater(g.needed(r, 1.25 * r["edge"] + 0.0015), 0.1865)
