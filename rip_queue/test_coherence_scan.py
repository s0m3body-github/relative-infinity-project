"""The frozen and renewed comparisons must use exactly the same preparations."""

import unittest
from . import coherence_scan as s


class Scan(unittest.TestCase):
    def test_orders(self):
        self.assertEqual(len(s.names()), 8)
        self.assertEqual(len(s.cols()), 910)
        self.assertEqual(len(s.ts.bank(True)), 102)
        self.assertEqual(s.names()[:2], ["fixed-shared", "fixed-renewed"])
        for a, b in zip(s.names()[::2], s.names()[1::2]):
            self.assertEqual(a.split("-")[0], b.split("-")[0])
