from fractions import Fraction as F
import unittest

from .chain import solve, unequal
from .meter import free


class Chain(unittest.TestCase):
    def test_two(self):
        for j,r in ((4,8),(6,7),(8,7)):
            z = solve(2,j,r,7)
            for n in range(1,8):
                self.assertEqual(z["values"][n],free(n,j,r)["signed"])

    def test_deadlines(self):
        x = solve(5,8,8,8)
        self.assertEqual(x["values"][4],F(1,2))
        self.assertEqual(x["values"][5],1)
        self.assertEqual(x["values"][6],1)
        self.assertEqual(x["violations"],0)

    def test_unequal_control(self):
        self.assertEqual(unequal(4,4,7,9)["gap"],0)
