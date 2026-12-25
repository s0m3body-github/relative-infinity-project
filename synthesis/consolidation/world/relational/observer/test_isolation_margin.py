"""Adverse controls for the finite arithmetic certificate."""
from math import pi, sin
import unittest
from . import isolation_margin as bound


class Margin(unittest.TestCase):
    def test_rotation_enclosures(self):
        for k in (1,3):
            previous = 0
            for i,(l,h) in enumerate(bound.rotation(k, bound.U//2, 1024)):
                x = pi*i/1024
                value = k*(x-sin(x))/4
                self.assertLessEqual(l,h)
                self.assertLessEqual(previous,l)
                self.assertLess(abs(value-(l+h)/(2*bound.U)), 1.e-12)
                previous = l

    def test_wrong_order_excluded(self):
        self.assertEqual(bound.window(3, -bound.U//4, 0, 64), (0,0))
        with self.assertRaises(ValueError):
            bound.window(3, 0, bound.U//2+1, 64)

    def test_decision_is_strict(self):
        self.assertEqual(bound.classify(1, 0, bound.U*3//8), "open")
        self.assertEqual(bound.classify(1, bound.U*3//8, bound.U), "open")
        self.assertEqual(bound.classify(3, bound.U//20, bound.U), "move")
        self.assertEqual(bound.classify(3, 0, bound.U//25), "still")
