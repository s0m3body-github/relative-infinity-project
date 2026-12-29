from fractions import Fraction as F
from math import comb
from unittest import TestCase
from .persistence import choose, count, crossing


class Persistence(TestCase):
    def test_exact_cost(self):
        for r in (F(1),F(1,2),F(1,8)):
            n,below,above = crossing(r)
            self.assertTrue(n%2)
            self.assertLess(below,F(19,20))
            self.assertGreaterEqual(above,F(19,20))
            self.assertEqual(above,count(n,r))

    def test_optimal(self):
        for q in (F(0),F(1,16),F(3,4),F(1)):
            for n in range(1,9):
                p = (1+q)/2
                trial = sum(comb(n,k)*p**k*(1-p)**(n-k)*F(1 if k*2==n else 2,2)
                            for k in range((n+1)//2,n+1))
                self.assertEqual(count(n,q),trial)
                self.assertEqual(choose(n,q),trial)
                self.assertEqual(choose(n,q,False),F(1,2))

    def test_hard_loss(self):
        self.assertIsNone(crossing(F(0)))
        self.assertEqual(crossing(F(1))[0],1)
