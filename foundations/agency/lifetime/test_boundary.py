from fractions import Fraction as F
import unittest

from . import boundary as b


class Coding(unittest.TestCase):
    def test_mix(self):
        for scenarios in (((F(1,98),F(0)),), ((F(0),F(7,72)),), b.MIX):
            self.assertEqual(b.enumerate_codes(scenarios), (F(23,32),F(0)))

    def test_low_bill(self):
        for rho in [F(0),F(1,13),F(1)]:
            p,cost = b.cheaper(rho)
            self.assertEqual(p,(5909-273*rho)/8192)
            self.assertEqual(cost,F(21,128))
        self.assertEqual(b.enumerate_codes(((F(0),F(0)),)),(F(5909,8192),F(21,128)))
