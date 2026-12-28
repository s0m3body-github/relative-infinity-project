from fractions import Fraction as F
import unittest

from .reset import B
from .codes import edge, enumerate_codes


class Codes(unittest.TestCase):
    def test_binary(self):
        z = enumerate_codes(18,2)
        self.assertEqual(z["programs"],128)
        self.assertEqual(z["accuracy"][0],F(10593,16384))
        self.assertEqual(z["accuracy"][1],B**20)
        self.assertEqual(z["delivery"][0],F(18785,32768))
        self.assertGreater(z["delivery"][1],B**20)

    def test_slip(self):
        self.assertEqual(enumerate_codes(18,2,edge())["delivery"][1],B**20)
        self.assertGreater(enumerate_codes(18,2,edge()/2)["delivery"][1],B**20)
