"""Check the filtering artifact, the temporal ceiling and mixture calibration."""
from fractions import Fraction as F
from itertools import permutations
from math import comb
import unittest
from .turns import bet, turn, windows


class Negative(unittest.TestCase):
    def test_artifact(self):
        def rate(n,k):
            rows = list(permutations(range(n)))
            return F(sum(turn([int(a<b) for a,b in zip(row,row[1:])],0,k) for row in rows),
                     len(rows))
        self.assertEqual(rate(4,1),F(5,12))
        self.assertEqual(rate(6,2),F(1,4))

    def test_constant(self):
        self.assertEqual(windows([1]*499,1)[0],0)
        self.assertEqual(windows([0,1]*124,1)[0],1)

    def test_calibration(self):
        for n in (1,9,83,166):
            for p in (0,.125,.25):
                val = sum(comb(n,k)*p**k*(1-p)**(n-k)*bet(k,n) for k in range(n+1))
                self.assertLessEqual(val,1+1e-12)
                if p==.25:
                    self.assertAlmostEqual(val,1)
