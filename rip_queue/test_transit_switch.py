"""Common probabilities and physically specified switches for the surviving pair."""

import unittest
from . import transit_switch as s


class Switch(unittest.TestCase):
    def test_features(self):
        x = s.flags(59516)
        self.assertTrue(x["fixed"])
        self.assertTrue(x["arc"])
        self.assertFalse(s.flags(59516 + 8 * s.tp.STRIDE)["fixed"])
        self.assertEqual(len(x), 26)
        self.assertEqual(s.OFFSET, 2 * 13 * s.tp.STRIDE)
