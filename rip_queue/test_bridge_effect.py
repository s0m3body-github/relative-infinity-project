"""Subtract two yields before optimizing, with the same probability for each event."""

import unittest
from . import bridge_effect as e


class Effect(unittest.TestCase):
    def test_pairs(self):
        for k in ("L", "H"):
            pairs = e.pairs(k)
            self.assertEqual(len(pairs), 2)
            for x, y in pairs:
                self.assertIn("target-" + k, (x, y))
                self.assertNotEqual(x, y)
        with self.assertRaises(ValueError):
            e.pairs("A")
