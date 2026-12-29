from unittest import TestCase
from fractions import Fraction
from .depth import circuit, profile, histogram, moment, family, signature


class Order(TestCase):
    def test_tiny(self):
        for r in (2,3,4):
            self.assertEqual(len(circuit(r,0)),2**(r-1)+r)
            for s in (0,1):
                members = circuit(r,s)
                hist = histogram(r,members)
                self.assertEqual(sum(hist.values()),4**r)
                self.assertEqual(moment(hist,r,1),sum(Fraction(3**x.bit_count(),16**r)
                                                       for x in members))

    def test_matching(self):
        a,b = [circuit(2,j) for j in (0,1)]
        for t in (1,2):
            self.assertEqual(profile(4,a,t,()),profile(4,b,t,()))
        self.assertNotEqual(profile(4,a,3,()),profile(4,b,3,()))
        self.assertEqual(signature(a)[:2],signature(b)[:2])
        self.assertNotEqual(signature(a)[2:],signature(b)[2:])
        row = family(2)
        self.assertEqual(row["gap"],"3/512")
        self.assertEqual(row["tv"],"3/128")
