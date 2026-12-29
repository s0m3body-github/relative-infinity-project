from fractions import Fraction as F
import unittest

from .contacts import H
from .codes import search


class Receiver(unittest.TestCase):
    def test_all_encoders(self):
        out = search(H, F(0), F(1))
        self.assertEqual(out["flags"], [])
        self.assertEqual(out["programs"], [64, 256])
        self.assertEqual(out["persistent"]["0"]["memory"], F(34, 64))
        self.assertEqual(out["persistent"]["0"]["bare"], F(33, 64))
        self.assertEqual(out["persistent"]["1"]["memory"], F(34, 64))
        self.assertGreaterEqual(out["swapped"]["memory"], F(34, 64))
