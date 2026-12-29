from fractions import Fraction as F
import unittest

from .front import forward
from .chain import solve


class Front(unittest.TestCase):
    def test_exact(self):
        for j,k in ((2,4),(4,2),(6,3),(7,6),(8,2)):
            self.assertEqual(forward(j,k,14),solve(k,j,8,14)["values"])

    def test_five(self):
        self.assertEqual(forward(6,2,5)[5],F(463,512))
        self.assertEqual(forward(8,3,7)[3],1)
