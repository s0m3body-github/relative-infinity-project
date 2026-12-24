"""Retain each spin column and every return probe in the intersecting tests."""

import unittest
from . import g_return_wave as w


class Return(unittest.TestCase):
    def test_schedule(self):
        self.assertEqual(sorted(w.ORDER), list(range(1, 17)))
        self.assertEqual(w.ORDER[0], 6)
        self.assertEqual(sorted(w.ORDER[:6]), list(range(4, 10)))
        for k in "AH":
            self.assertEqual(w.g.config(k, 0).counts + (4,), w.g.config(k).counts)
