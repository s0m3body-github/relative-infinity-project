from fractions import Fraction as F
import unittest
from . import noise as n
from .cut import error


class NoiseTests(unittest.TestCase):
    def test_inverse(self):
        for e in n.NOISE.values():
            for length in (1, 4, 8):
                for value in (F(0), F(1, 2), F(99, 100), F(1)):
                    cost = n.minimum(e, length, value)
                    self.assertGreaterEqual(n.maximum(e, length, cost), value)
                    if cost:
                        self.assertEqual(n.maximum(e, length, cost), value)

    def test_rare(self):
        for e in n.NOISE.values():
            self.assertEqual(n.maximum(e, 3, F(0)), 1-F(3, 4)**3 if not e else 0)
            for s in (1, 3):
                x = error(s)
                self.assertEqual(n.reversal(F(0), 4, s, F(0)), 2*x*(1-x))
                self.assertEqual(n.reversal(e, 4, s, F(0)), n.reversal(e, 4, s, F(0), True))

    def test_enumerate(self):
        for e in n.NOISE.values():
            for r in (F(0), n.RATE):
                for early in (False, True):
                    self.assertEqual(n.paths(e, 3, r, early), n.reversal(e, 3, 3, r, early))

    def test_adapt(self):
        for e in n.NOISE.values():
            self.assertEqual(n.policies(e), 3**3*16)
