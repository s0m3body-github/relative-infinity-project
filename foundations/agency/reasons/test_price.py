"""Disturbance and exact value when the line can be changed only in blocks."""
from fractions import Fraction as F
import unittest
from . import price as p


class Price(unittest.TestCase):
    def test_equal_cost(self):
        q = F(7,8)
        a = p.records(q, F(1,2), 0, 1)
        b = p.records(q, F(1,2), F(1,2), F(1,2))
        self.assertEqual(a[:4], (F(7,32), F(7,32), F(23,32), F(23,32)))
        self.assertEqual(b[:4], (F(7,32), 0, F(1,2), F(23,32)))

    def test_side_channel(self):
        d, shift, erased, kept, flip, coin = p.records(F(7,8), F(3,4), 1, F(1,3))
        self.assertEqual(shift, 0)
        self.assertEqual(flip, erased)
        self.assertGreater(coin, erased)
        self.assertLessEqual(coin, kept)

    def test_change_points(self):
        q = F(7,8)
        self.assertEqual(p.values(q,3,3)[2], F(147,128))
        self.assertEqual(p.values(q,3,1)[2], F(441,1024))
        for h in range(1,17):
            for block in (1, 2, 3, 5, h):
                self.assertEqual(p.values(q,h,block)[2] > 1, h >= 3 and block >= 3)

    def test_no_obstruction(self):
        for q in (F(0), F(1)):
            for h in (1, 4, 9):
                self.assertEqual(p.values(q,h,1)[2], q/2)
