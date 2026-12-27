from fractions import Fraction as F
from unittest import TestCase
from . import cross as x


class Crossing(TestCase):
    def test_covariance(self):
        j = x.pair(F(16, 25), F(1), F(0))
        self.assertEqual(j[1, 1]-F(16, 25)**2, F(63, 1250))
        a, b = x.steps(j)
        self.assertEqual(a-b, F(63, 625))

    def test_exchange(self):
        j = x.pair(F(3, 4), F(1), F(0))
        self.assertEqual(x.word(j, 0), x.word(j, False))
        self.assertNotEqual(x.word(j, 0), x.word(j, 1))
        self.assertEqual(x.score((0,1,1,0)), 1)
        self.assertEqual(x.score((1,0,1,0)), -1)
        self.assertEqual(x.score((1,1,1,0)), 0)

    def test_control(self):
        for v,r,e in [(1,1,0),(F(1,2),1,0),(F(2,3),0,0),(F(2,3),1,F(1,2))]:
            self.assertIsNone(x.deadline(*x.steps(x.pair(v,r,e))))

    def test_risk(self):
        self.assertEqual(x.deadline(F(1,2), F(0))["blocks"], 6)
        self.assertEqual(x.deadline(F(1), F(0))["blocks"], 1)
