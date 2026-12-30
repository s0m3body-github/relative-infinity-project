from fractions import Fraction
from itertools import product
from unittest import TestCase

from .switch import natural, occupants, pointer, trajectory
from .word import persistent


class SwitchingTests(TestCase):
    def test_return(self):
        row = (1, 0, 3, 2)
        self.assertEqual(trajectory(row, 0, [0, 2], False), 2)
        self.assertEqual(trajectory(row, 0, [0, 2], True), 0)
        for command in range(3):
            self.assertEqual(trajectory(row, 1, [command]*2, False),
                             trajectory(row, 1, [command]*2, True))

    def test_all_triples(self):
        for abc in product(range(4), repeat=3):
            self.assertEqual(pointer(abc, 2), persistent(abc))

    def test_feedback(self):
        a, b = occupants(2, 0)
        self.assertEqual(a["switch"]-b["switch"], Fraction(1, 3))
        self.assertEqual(a["latched"], b["latched"])
        self.assertEqual(a["reused"], b["reused"])

    def test_same_bit(self):
        self.assertEqual(natural(2)["repeated"], "7/9")
        self.assertEqual(natural(2)["fresh"], "10/9")
