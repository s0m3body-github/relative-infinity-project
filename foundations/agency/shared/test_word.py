import unittest
from fractions import Fraction as F

from .word import compare, shares


class Word(unittest.TestCase):
    def test_duplicates(self):
        for n in range(1, 6):
            self.assertEqual(shares([0, (1<<n)-1], n), [F(1,n)]*n)
        self.assertEqual(shares([0, 7], 4), [F(1,3)]*3 + [0])

    def test_parity(self):
        self.assertEqual(shares([0, 3, 5, 6], 3), [F(2,3)]*3)
        self.assertEqual(shares(range(16), 4), [1]*4)

    def test_open_vs_tickets(self):
        # The same two records in two different prior states are deterministic.
        for ticket in (0, 15):
            self.assertEqual(compare([ticket]), (0, 0, 0))
        self.assertEqual(compare([0,0,0,15]), (F(3,4), F(3,4), F(3,4)))
        self.assertEqual(compare(range(16)), (4, 4, F(15,8)))

    def test_conditional_order(self):
        self.assertEqual(compare([0,0,2,3]), (F(17,12), F(3,2), F(5,4)))
