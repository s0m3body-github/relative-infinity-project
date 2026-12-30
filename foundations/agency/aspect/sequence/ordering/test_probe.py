from fractions import Fraction as F
import unittest
from . import probe as p


class ProbeTests(unittest.TestCase):
    def test_support(self):
        for size in (1, 2, 3):
            for prob in (F(1, 16), F(1, 8), F(1, 4)):
                for lam in (F(1, 9), F(1, 2), F(3, 4), F(1), F(2), F(7)):
                    self.assertEqual(p.value(size, prob, lam), p.exhaust(size, prob, lam))

    def test_one(self):
        for prob in (F(1, 16), F(1, 8)):
            for q in (F(1, 8), F(1, 4), F(1, 2), p.TARGET):
                value = p.minimum(1, prob, q)["floor"]
                direct = min(q*(1-prob), q*prob/p.RATE if q <= p.RATE else
                             prob+(q-p.RATE)*(1-2*prob)/(1-p.RATE))
                self.assertEqual(value, direct)

    def test_trials(self):
        for prob in (F(1, 10), F(1, 4), F(1, 64)):
            n = p.budget(prob)
            self.assertGreaterEqual(1-(1-prob)**n, F(95, 100))
            self.assertLess(1-(1-prob)**(n-1), F(95, 100))

    def test_observer(self):
        for length in (4, 8):
            for prob in (F(1, 16), F(1, 8)):
                v = p.minimum(length, prob, p.TARGET)
                self.assertGreater(v["floor"], 0)
                self.assertLessEqual(v["floor"], p.TARGET*(1-prob)**length)
                self.assertEqual(v["floor"], v["slope"]*p.TARGET-p.value(length, prob, v["slope"]))
