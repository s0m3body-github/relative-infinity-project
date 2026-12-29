from fractions import Fraction as F
import unittest

from .questions import compare, offered, prepared
from .station import SELECT


class Questions(unittest.TestCase):
    def test_blind(self):
        for n in (1,2,4):
            self.assertEqual(compare(F(0),n,3)["free"],F(3,4))

    def test_one(self):
        for b in (F(1,2),F(1)):
            for cost in (1,3):
                z = compare(b,1,cost)
                self.assertEqual(z["free"],z["single"])
                self.assertEqual(z["free"],z["fixed_gate"])

    def test_simulable(self):
        for b in (F(1,4),F(1,2)):
            self.assertEqual(offered(b,SELECT,3),prepared(b,"EEE"))
            self.assertEqual(compare(b,2,3)["free"],compare(b,2,3)["equal"])
