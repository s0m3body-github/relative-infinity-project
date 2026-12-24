"""Both digitizations share the same 3s signal and one scale."""

from fractions import Fraction
import unittest
from . import radial_native as n


class Native(unittest.TestCase):
    def test_limit(self):
        mark = n.r.g_marks.native()
        lo, hi = n.edges(mark)
        self.assertAlmostEqual(float(hi), mark["edge"], places=14)
        self.assertLess(float(hi), n.r.g_marks.edge())
        self.assertGreater(lo, 0)
        self.assertTrue(lo < Fraction(0.05313 / 1.25))
        self.assertLess(hi, Fraction(0.05313 / 1.25))
