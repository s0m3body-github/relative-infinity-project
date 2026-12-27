"""Timing transfer predictions before running the new stream."""
import unittest
from . import timing as t


class TestTiming(unittest.TestCase):
    def test_orders(self):
        for first in (-1, 1):
            for delay in t.RANGE:
                for d in (0, 1):
                    for a in (0, 1):
                        for c in (0, 1):
                            v = t.group(1, 0, (a, c, 0, True), d, first, 0, t.SHIFTS, delay)
                            self.assertEqual(v, (0, 1) if a+c == d else (1, 0))

    def test_cross(self):
        for first in (-1, 1):
            for i, example in enumerate(t.seeds()):
                case, d, m, h = example
                offsets = tuple((j+i) % 7-3 for j in range(6))
                self.assertEqual(t.ticks(case, d, m, first, 0, t.SHIFTS, offsets), (h, h))

    def test_coarse_and_independent(self):
        for first in (-1, 1):
            z = t.count(first)
            self.assertEqual(z["read"], 1.)
            self.assertEqual(z["histories"], 32*7**6)
            iid = t.count(first, independent=True)
            self.assertTrue(.5 < iid["read"] < 1.)
            self.assertEqual(iid["histories"], 32*7**24)

    def test_no_contact(self):
        for first in (-1, 1):
            self.assertEqual(t.count(first, forced=3)["read"], 1)
            self.assertEqual(t.count(first, suppressed=True)["read"], .5)
            self.assertEqual(t.count(first, broken=True)["read"], .5)
