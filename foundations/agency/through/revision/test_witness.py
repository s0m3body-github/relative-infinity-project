import unittest
from math import sqrt

from . import witness as w


class TestWitness(unittest.TestCase):
    def test_integer_frontier(self):
        self.assertEqual(w.caps(4, 4, 2), (128, 16, 8))
        self.assertEqual(w.caps(-4, 3, 2), (100, 14, 8))
        self.assertEqual(w.caps(4, -4, 1), (64, 8, 8))

    def test_missing_one_row(self):
        self.assertEqual(w.slope(150), 4)
        self.assertEqual(w.slope(151), 3)
        self.assertAlmostEqual(w.exchange("partial"), 2.5)
        self.assertAlmostEqual(w.exchange("ideal"), sqrt(8))
        self.assertAlmostEqual(w.exchange("local"), 2.)

    def test_adverse(self):
        for label in ("erase", "unmarked", "one_leak", "shadow"):
            self.assertAlmostEqual(w.exchange(label), 0)
        for label in ("side_copy", "source_leak", "ordered", "shared_flip"):
            self.assertAlmostEqual(w.exchange(label), sqrt(8))

    def test_prior(self):
        self.assertEqual(w.floor(2.5), 0)
        self.assertEqual(w.floor(sqrt(8), ns=True), 0)
        self.assertAlmostEqual(w.floor(sqrt(8)), 1)
        self.assertAlmostEqual(w.floor(4, ns=True), 1)
        self.assertEqual(w.floor(2.6, leak=.1), 0)
        self.assertAlmostEqual(w.floor(.9*sqrt(8)+.4, leak=.1), .9)

    def test_tag_identity(self):
        for t in range(256):
            for bit in (0, 1):
                self.assertEqual(w.direct(t, bit), (1-2*bit)*w.slope(t))

    def test_nonsignalling_counterexample(self):
        # Flip one entry at the second setting. A parity box still reaches 3.5.
        self.assertAlmostEqual(w.exchange("partial_ns"), 3.5)
        self.assertEqual(w.floor(3.5, ns=True), 0)
        self.assertAlmostEqual(w.floor(3.75, ns=True), .5)
