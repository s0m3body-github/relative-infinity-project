from fractions import Fraction as F
import unittest

from .price import compare


class Price(unittest.TestCase):
    def test_baseline(self):
        for trusted in (0,1):
            z = compare((7,1),1,0,trusted,F(1,2))
            self.assertEqual(z["free"],z["equal"])
            self.assertEqual(z["free"],z["pool"])
            self.assertEqual(z["free"],F(6665081,1677721600) if trusted else F(9893745,4966055936))

    def test_no_purchase(self):
        x = compare((1,1),3,0,1,F(1))
        self.assertEqual(x["skip"],x["free"])

    def test_no_signal(self):
        for z in ((7,1),(3,2),(5,8)):
            x = compare(z,1,1,0,F(0))
            self.assertEqual(x["skip"],x["free"])
