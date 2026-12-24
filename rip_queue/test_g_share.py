"""The numerator uses only six S-wave channels with one per sector."""

import unittest
from . import g_share as g


class Share(unittest.TestCase):
    def test_select(self):
        atom = g.p.rec.assemble("H", "base")
        b = g.Middle(atom)
        self.assertEqual(len(b.index), 6)
        self.assertEqual([x[0] for x in b.channels], list(range(4, 10)))
        self.assertTrue(all(b.old[:, k].shape == (2,) for k in range(6)))
