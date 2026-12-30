from fractions import Fraction as F
import unittest
from . import learn as l


class TrainingTests(unittest.TestCase):
    def test_short(self):
        for d in (1, 2, 3):
            for h in (1, 2):
                for ok in (False, True):
                    self.assertEqual(l.recursion(d, h, ok), l.mark(d, h, ok))
                for n in range(2, 6):
                    for k in range(1, n):
                        p, q = (l.mark(d, h, v) for v in (True, False))
                        for replace in (False, True):
                            self.assertEqual(l.enumerate_final(n, k, p, q, replace),
                                             l.effect(n, k, p, q, replace))

    def test_no_marks(self):
        self.assertEqual(l.effect(32, 17, F(0), F(0), False), 0)
        self.assertEqual(l.effect(32, 17, F(1), F(0), False), 1-F(3, 4)**17)
        self.assertEqual(l.effect(32, 17, F(1), F(1), False), F(3, 4)**15*(1-F(3, 4)**17))

    def test_random(self):
        for x in (F(0), F(3, 4), F(1)):
            self.assertEqual(l.effect(32, 17, x, x, False), l.effect(32, 17, x, x, True))
