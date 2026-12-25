"""Calibrated message and online state costs are different counts."""
from fractions import Fraction as F
from unittest import TestCase
from . import catalogue as c


class Catalogue(TestCase):
    def test_closed_interval(self):
        values = set(c.slopes(1800))
        self.assertIn(F(11,200),values)
        self.assertIn(F(101,1800),values)
        self.assertEqual(list(c.slopes(18)),[F(1,18)])

    def test_three_small_automata(self):
        for q,k,m in [(128,5,486),(216,15,2269),(256,22,3926)]:
            data = c.table(q)
            self.assertEqual((data["messages"],data["states"]),(k,m))
            self.assertEqual(data["explicit"],m)
            self.assertFalse(data["flags"])

    def test_centered_gain(self):
        a,b = c.band(50),c.band(52)
        self.assertEqual(a["bits"],0)
        self.assertEqual(b["bits"],2)
        self.assertEqual(b["decisions"],["10","00","01"])
