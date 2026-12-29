"""Check lamp and counter on actual histories rather than supplied frequencies."""
from fractions import Fraction as F
from itertools import product
from math import log
import unittest
from .lamp import lamp, repeat, mix, binary, verify_block, price, block


class TestLamp(unittest.TestCase):
    def test_histories(self):
        for limit in range(1,8):
            for p in (F(0),F(1,7),F(1,2),F(5,6),F(1)):
                a = b = 0
                for seq in product((0,1), repeat=limit+1):
                    prob = p**sum(seq)*(1-p)**seq.count(0)
                    a += prob*repeat(seq)
                    b += prob*sum(prob_k*lamp(seq[:k+1]) for k,prob_k in mix(limit))
                self.assertEqual(a,b*2)
                self.assertTrue(0<=binary(float(p))-float(a)/log(2)+1e-14)
                self.assertLess(binary(float(p))-float(a)/log(2),1/limit/log(2))

    def test_signals(self):
        self.assertEqual(lamp((1,0)),1)
        self.assertEqual(lamp((0,0,1)),1)
        self.assertEqual(lamp((0,0,1,1)),0)
        self.assertEqual(repeat((1,1,0)),0)
        self.assertEqual(repeat((0,1,1)),F(3,2))

    def test_cost(self):
        self.assertEqual(price(1)["mean"],1)
        for k in range(1,10):
            self.assertFalse(verify_block(k)["flags"])
        for p in (0,.5,1):
            self.assertFalse(block(p,256)["flags"])
