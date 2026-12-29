from fractions import Fraction as F
import unittest

from .latch import Audit


class Latch(unittest.TestCase):
    def test_two_signs(self):
        z = Audit(8,6,6,1)
        row = z.inspect((2,6),"II")
        self.assertTrue(row["zero"])
        self.assertEqual(row["opening"],F(91,128))
        self.assertEqual(row["gain"],F(91,128)*(F(605,3328)-F(11,64)))
        self.assertEqual(row["which"],"O")
        self.assertEqual(row["confidences"],[F(9,13),F(9,37)])

    def test_impossible(self):
        z = Audit(8,0,8,0)
        self.assertEqual(z.inspect((2,6),"II")["gain"],0)
        z = Audit(8,8,8,1)
        self.assertFalse(z.inspect((2,6),"IO")["zero"])
        self.assertEqual(z.inspect((2,6),"IO")["gain"],0)
