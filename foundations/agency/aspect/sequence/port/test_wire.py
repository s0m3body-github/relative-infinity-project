import unittest
from fractions import Fraction as F
from . import wire as w
from .. import mirror


class PortTests(unittest.TestCase):
    def test_return(self):
        for a in w.RATES.values():
            for s in range(-9, 10):
                q = w.prob(a, s)
                self.assertEqual(q, 1-w.prob(a, -s))
                self.assertEqual(w.z(a, s), q*w.z(a, s+1)+(1-q)*w.z(a, s-1))
                self.assertEqual(w.up(a, s, 1, -1), 0)

    def test_full_tree(self):
        for rate in (F(1, 8), F(2, 5), F(1, 2)):
            for r in (F(0), F(3, 7), F(1)):
                for n, k, m in ((3, 1, 1), (1, 2, 3), (3, 0, 3)):
                    trace = w.direct(rate, r, n, k, m)
                    score = w.accuracy(rate, r, n, k, m)
                    self.assertEqual(trace["majority"], score)
                    self.assertEqual(trace["optimal"], score)
                    self.assertEqual(trace["prefix"], 0)
                    self.assertEqual(trace["suffix"], 0)

    def test_exact_mirror(self):
        a = F(1, 8)
        for n in (1, 3, 5):
            for m in (1, 3, 5):
                target = (1+mirror.delta("sharp", n)*mirror.delta("sharp", m))/2
                self.assertGreaterEqual(w.accuracy(a, F(1), n, 2*n, m), target)
                self.assertEqual(w.accuracy(a, F(0), n, 2*n, m), F(1, 2))

    def test_null(self):
        self.assertEqual(w.accuracy(F(1, 2), F(1), 5, 6, 3), F(1, 2))
        self.assertEqual(w.accuracy(F(1, 8), F(1), 3, 0, 3), F(1, 2))
        with self.assertRaises(ValueError):
            w.accuracy(F(1, 8), F(1), 4, 6, 3)
