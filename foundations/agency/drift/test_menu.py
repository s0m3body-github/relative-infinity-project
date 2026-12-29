from fractions import Fraction as F
import unittest
from .menu import TwoActions


class Menu(unittest.TestCase):
    def test_overlap(self):
        z = TwoActions(8,6,6,1)
        self.assertEqual(z.inspect((2,6),"II")["pair"],"O-")
        self.assertEqual(z.inspect((2,6),"II")["gain"],F(231,32768))
        self.assertEqual(z.inspect((2,6),"IO")["gain"],0)

    def test_shortfall(self):
        z = TwoActions(8,6,6,1).run((8,8),3)
        self.assertGreater(z["latch"],F(15921508173,68719476736))
        self.assertEqual(z["latch"],z["all"])
