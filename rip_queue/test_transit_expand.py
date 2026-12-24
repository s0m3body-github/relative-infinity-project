"""The large coherent library must retain the small-library controls."""

import unittest
from . import transit_expand as e


class Expand(unittest.TestCase):
    def test_requirements(self):
        for k, m in (("nominal", 398), ("ten", 526), ("all", 654)):
            cols, idx = e.selection(k)
            self.assertEqual(len(cols), m)
            self.assertEqual(len(set(idx)), m)
            self.assertTrue(all(i < 654 for i in idx))
            self.assertEqual(len([v for v in cols if v[0] == 16.5]), 60)
            self.assertEqual(len([v for v in cols if v[0] == 30]), 24)
