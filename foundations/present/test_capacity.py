"""What can a remote choice change before a light signal arrives?"""
import unittest
from fractions import Fraction as F

from simulator.present.capacity import (Policy, allocate, envelope, frontier,
                                        masked, priority, tv)


class Capacity(unittest.TestCase):
    def test_limit(self):
        for d in (F(0), F(1, 16), F(1, 4), F(1, 2), F(1)):
            law = envelope(d)
            self.assertEqual(law.reliable, min(1, F(1, 2)+d))
            self.assertEqual(law.leak, min(F(1, 2), d))

    def test_priority(self):
        self.assertEqual(priority(1).leak, 1)
        self.assertEqual(priority(F(1, 2)).leak, F(1, 2))
        self.assertEqual(priority(F(1, 2)).exposed, 1)
        self.assertEqual(envelope(0).leak, 0)
        self.assertEqual(envelope(0).reliable, F(1, 2))
        self.assertRaises(ValueError, Policy, 1, 1, F(3, 4), F(1, 2))
        self.assertRaises(ValueError, Policy, 2, 1, 0, 0)

    def test_channel(self):
        solo = allocate((1, 0), 0, 1, True)
        both = allocate((1, 1), 0, 1, True)
        self.assertEqual(solo["reply"], 1.)
        self.assertEqual(both["reply"], 1.)
        self.assertEqual(solo["early"], both["early"])
        for coin in (0, 1):
            self.assertEqual(allocate((1, 0), coin, 1, True)["final"], (1, 0))
            self.assertEqual(sum(allocate((1, 1), coin, 1, False)["early"]), 1)

    def test_exact(self):
        self.assertEqual(frontier(2)["tested"], 54)
        self.assertEqual(frontier(2)["worst"], [1, 2, 2])
        self.assertEqual(frontier(1)["worst"], [0, 1])
        self.assertEqual(tv([0, 0, 0, 1], [1, 0, 1, 1]), F(1, 2))
        self.assertEqual(masked(), dict(local=0, joint=1, with_copy=1))
