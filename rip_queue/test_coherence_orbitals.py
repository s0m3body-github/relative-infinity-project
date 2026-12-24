"""The two enlarged atoms must both be evaluated with the same physical weights."""

import unittest
from . import coherence_orbitals as q


class Targets(unittest.TestCase):
    def test_select(self):
        for mode, length in zip(q.c.cs.MODES, [526, 654, 782, 1038], strict=True):
            c, j = q.select(mode)
            self.assertEqual(len(set(j)), length)
            self.assertEqual(len(set(x[:3] for x in c)), length)
            self.assertEqual(j[-1], 1037)
            self.assertEqual(c[-1][:2], ("p1", 34))
            self.assertEqual(c[-65][:2], ("p1", 36))
