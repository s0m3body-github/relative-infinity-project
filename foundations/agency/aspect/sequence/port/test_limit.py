import unittest
from fractions import Fraction as F
from collections import Counter
from itertools import product
from . import wire as w, limit as l


class BarrierTests(unittest.TestCase):
    def test_coupling(self):
        for a in w.RATES.values():
            for s in range(-5, 6):
                q = w.prob(a, s)
                for r in (F(0), w.threshold(a), F(1)):
                    up, down = l.match(a, r, s)
                    self.assertEqual(up+down, 1-((1-a)-q))
                    self.assertEqual(w.prob(a, -s), 1-q)
                    for x, y in product((-1, 1), repeat=2):
                        # x or y written on acceptance after a matched high or low output.
                        high = (1-r)*q+r*(q*(x == 1)+a*(y == 1))
                        self.assertGreaterEqual(high, up)

    def test_barrier(self):
        for (a, rates) in [(F(1, 8), (F(1, 4),)), (F(1, 8), (0, 0, 0, 1)),
                           (F(1, 8), (1, 0, 0)), (F(2, 5), (F(1, 10),))]:
            t, radius = l.certificate(a, rates)
            for s in range(radius-2, radius+7):
                bound = lambda j: l.barrier(t, radius, j)
                self.assertGreaterEqual(l.extend(a, rates, s, bound), bound(s))
            K = rates*4
            x, e = l.iterate(a, K, t, radius, 64)
            self.assertLessEqual(x, l.extend(a, K, 0, bound))
            self.assertLessEqual(l.extend(a, K, 0, bound), x+e)
        with self.assertRaises(ValueError):
            l.certificate(F(1, 8), (F(3, 7),))

    def test_first_passage(self):
        for p in (F(0), F(3, 8), F(1, 2), F(7, 8)):
            for s in (1, 2, 5):
                law = Counter({s: F(1)})
                for k in range(14):
                    self.assertEqual(l.unhit(s, k, p), sum(law.values()))
                    nxt = Counter()
                    for i, v in law.items():
                        nxt[i+1] += p*v
                        if i > 1:
                            nxt[i-1] += (1-p)*v
                    law = nxt

    def test_feasible(self):
        for a in w.RATES.values():
            for r in (w.threshold(a), F(3, 4), F(1)):
                for n in (1, 3):
                    self.assertGreaterEqual(w.accuracy(a, r, n, 18, n), l.floor(a, r, n, 18, n, n))
