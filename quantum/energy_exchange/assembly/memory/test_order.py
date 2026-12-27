"""Predictions for the local reading, including controls that should lose it."""
import unittest
from itertools import product
from . import order as o


class TestOrder(unittest.TestCase):
    def test_one_slot(self):
        for a, c, d, b, m in product(range(2), repeat=5):
            out = o.flight((b,), (a,), (c,), d, m)
            self.assertEqual(out, ((b if a+c == d else m,), b if a+c == d else m))

    def test_optimum(self):
        for k, expected in enumerate((.5, 11/16, 7/8, 15/16, 1)):
            self.assertEqual(o.search(k)["best"], expected)

    def test_silence_and_transfer(self):
        for mode, record, read in (("normal", 1, 1), ("blank", 1, .5),
                                   ("flip", 1, 0), ("mute", 1, .5),
                                   ("one", .5, .5), ("reverse", 1, .5),
                                   ("independent", .5, .5)):
            row = o.challenge(mode)
            self.assertEqual((row["retained"], row["read"]), (record, read))

    def test_relearn(self):
        for mode, changes in (("repeat", 0), ("switch", 1)):
            row = o.challenge(mode)
            self.assertEqual(row["read"], 1)
            self.assertEqual(row["second_changes"], changes)

    def test_order_matters(self):
        for delay, expected in ((-1, 1), (0, 1), (1, .5)):
            self.assertEqual(o.challenge("normal", delay)["read"], expected)
