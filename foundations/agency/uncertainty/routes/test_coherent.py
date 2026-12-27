from fractions import Fraction as F
from unittest import TestCase
from . import coherent as q


class Reference(TestCase):
    def test_spectral(self):
        self.assertEqual([q.best(n)[1] for n in range(1,9)],[1,1,2,3,5,9,14,28])
        for n in range(1,6):
            self.assertEqual(q.blocks(n),q.independent(n))

    def test_control(self):
        self.assertEqual(q.drop(1,2)[0],F(1))
        self.assertEqual(q.drop(1,6)[0],F(1,9))
        self.assertEqual(q.drop(2,6)[0],F(3,4))
