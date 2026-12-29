from fractions import Fraction as F
import unittest

from .scale import fixed, compare, tail
from .meter import ahead
from .passage import stopped, certify


class Scale(unittest.TestCase):
    def test_schedule(self):
        for j in (2,4,6,7):
            for n in range(1,13):
                value = max(ahead(j,8,m,n-m) for m in range(1+n))
                self.assertEqual(value,(1+fixed(j,2,n))/2)

    def test_adaptive(self):
        self.assertEqual(tail(4,4,1),F(1,4))
        self.assertEqual(tail(4,4,2),0)
        z = compare(6,4)
        self.assertGreaterEqual(z["lower_ppb"],900000000)

    def test_signed_walk(self):
        # Direct path enumeration retains negative exits, timeouts and wrong parities.
        from itertools import product
        for j,k,h,n in ((2,2,2,8),(6,2,3,10),(4,3,2,9),(7,4,1,7)):
            signed = 0
            for path in product((-1,1), repeat=n):
                w,sign,count,x = 1,1,0,0
                for step in path:
                    w *= 8+j*step
                    if count==k:
                        continue
                    x += step
                    if abs(x)==h:
                        count += 1
                        sign *= x//h
                        x = 0
                signed += w*sign*(count==k)
            self.assertEqual(stopped(j,k,h,n),F(signed,16**n))

    def test_shortest_threshold(self):
        z = certify(6,2,compare(6,2))
        n,h = z["slots"],z["level"]
        self.assertLess(stopped(6,2,h,n-1),F(4,5))
        self.assertGreaterEqual(stopped(6,2,h,n),F(4,5))
