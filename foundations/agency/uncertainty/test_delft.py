from fractions import Fraction as F
from unittest import TestCase
from . import delft as d


class Instructions(TestCase):
    def test_exact(self):
        self.assertEqual(d.base(2, 1), F(15, 16))
        self.assertEqual(d.base(2, 2), F(9, 16))
        self.assertEqual(d.price(F(1, 4), F(1, 8)), 0)
        self.assertEqual(d.price(F(1, 4), F(1)), 2)
        self.assertEqual(d.price(F(1, 4), F(1, 4)), 0)

    def test_local(self):
        for plus in (0, 1):
            table = d.allowed(plus)
            self.assertEqual(sorted(table), list(range(4)))
            for losing, (x, y) in table.items():
                for j in range(4):
                    a, b = divmod(j, 2)
                    self.assertEqual(x[a]*y[b] == (-1)**(a*(b^plus)), losing != j)
