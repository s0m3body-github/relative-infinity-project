"""Check the first reachable joint observation and two illumination settings."""
from fractions import Fraction as F
import unittest
from .split import atoms, check, moments, first, settings


class Address(unittest.TestCase):
    def test_published(self):
        self.assertEqual(first(2,0,F(1,2),F(1,2)),F(3,512))

    def test_physical_masks(self):
        from collections import Counter
        from ..photons.depth import circuit
        for ell in range(4):
            high = sum(2<<(2*i) for i in range(ell))
            free = [x for x in range(64) if not x&high]
            for k in (0,1):
                accept = set(circuit(3,k))
                p = F(1,2)
                vals = Counter(sum((x|y|high) in accept for y in free) for x in free)
                expected = [sum(F(k,len(free))**j*v for k,v in vals.items())/len(free)
                            for j in range(5)]
                self.assertEqual(moments(atoms(3,ell,k),3,ell,p,p,4),expected)

    def test_sharp(self):
        for r in range(2,5):
            for ell in range(r+1):
                self.assertFalse(check(r,ell)["flags"])
                if r==ell:
                    self.assertEqual(abs(first(r,ell,*settings(r,ell))),1)
