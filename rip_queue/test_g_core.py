"""One-sided reduction keeps largest dual independent of both absolute totals."""

import unittest
from . import g_core as g


class Core(unittest.TestCase):
    def test_subsets(self):
        names = list(g.subsets())
        self.assertEqual(len(names), 15)
        self.assertEqual(len(set(names)), 15)
        self.assertIn(("S", "D"), names)
        self.assertEqual(len(names[-1]), 4)
