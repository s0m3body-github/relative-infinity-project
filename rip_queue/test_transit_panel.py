"""Reproduce the original fit and preserve the reserved test before changing physics."""

import unittest
from . import transit_panel as tp


class Panel(unittest.TestCase):
    def test_locked(self):
        names = [z[:3] for z in tp.columns()]
        self.assertEqual(len(set(names)), 826)
        self.assertEqual(len(names), 826)
        self.assertEqual(len(tp.components()), 45)
        self.assertAlmostEqual(sum(w for _, w in tp.components()), 1.0)
        self.assertTrue(all(u == 54.3943 for u, n, j in names[698:]))
