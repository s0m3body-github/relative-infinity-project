"""Look for exactly mistaken attribution and selection by blind correction."""
from fractions import Fraction as F
import unittest
from .drift import specimen, observe, recover, scan, alternator


class Damage(unittest.TestCase):
    def test_blind(self):
        for name in ("A","B","stored","channel"):
            v = specimen(name)
            for rho in [F(1,10),F(2,3)]:
                data = observe(v,rho)
                inferred = recover(data["lag"],data["ones"][:17])
                self.assertEqual(inferred,(rho,v))

    def test_unidentifiable(self):
        a,b = [observe(specimen(k),F(0)) for k in ("stored","coin")]
        self.assertEqual(a,b)
        self.assertIsNone(recover(a["lag"],a["ones"][:17]))

    def test_violation(self):
        self.assertLess(alternator(),0)
        self.assertGreater(scan("stored",F(1,2))["excess2"],0)
