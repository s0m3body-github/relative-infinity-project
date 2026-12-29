from fractions import Fraction as F
from math import comb
from unittest import TestCase
from .window import cap, interval, polynomial, variance, direct


class Norm(TestCase):
    def test_endpoints(self):
        for n in range(1,11):
            self.assertEqual(interval(n,0,0), F(1,comb(2*n,n)))
            self.assertEqual(direct(n,0,n),1)
            self.assertEqual(interval(n,0,n),1)
            self.assertEqual(variance(polynomial(0,0),n),1)
        self.assertEqual(cap(3,1),F(3,4))
        self.assertEqual(cap(5,2),F(5,6))

    def test_center(self):
        for n in range(2,18,2):
            for b in range(n//2):
                self.assertEqual(cap(n,b),F(comb(n,b),comb(n,n//2)))
                self.assertEqual(interval(n,n//2-b,n//2+b),cap(n,b))

    def test_direct_and_prediction(self):
        for n in range(1,8):
            for low in range(n+1):
                for high in range(low,n+1):
                    self.assertEqual(interval(n,low,high), direct(n,low,high))
                    self.assertEqual(interval(n,low,high), interval(n,n-high,n-low))

    def test_invalid(self):
        for n,b in ((1,1),(4,2),(4,-1)):
            with self.assertRaises(ValueError):
                cap(n,b)
