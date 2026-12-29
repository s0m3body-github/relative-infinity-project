from fractions import Fraction as F
import unittest

from .sides import investigate, price_interval
from .front import survival
from .contacts import H


class Sides(unittest.TestCase):
    def test_limit(self):
        args = (2,4),1,H,False,False
        z = survival(*args,F(3,4))
        lower, upper = price_interval(z, z["skip"][0][0])
        self.assertEqual(lower, F(21,8191))
        self.assertGreaterEqual(upper, lower)
        self.assertIsNone(price_interval(z, F(9,64)))

    def test_both_pieces(self):
        z = investigate("241200")
        self.assertGreaterEqual(len(z["pieces"]), 2)
        self.assertFalse(z["points"]["3/4"])
