"""Protect the earlier joint bands while pricing the 70 degree disagreement."""

import unittest
from . import resolved_middle as rm


class Middle(unittest.TestCase):
    def test_select(self):
        self.assertEqual(len(rm.PRESERVE), 12)
        self.assertFalse(set(rm.SIDE) & set(rm.PRESERVE))
        for i in rm.SIDE:
            self.assertTrue(rm.rs.km.ROWS[i]["priority"])
            self.assertEqual(rm.rs.km.ROWS[i]["angle"], 70)
