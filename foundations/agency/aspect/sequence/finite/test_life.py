from fractions import Fraction as F
import unittest
from . import life
from .cap import q


class LifetimeTests(unittest.TestCase):
    def test_equations(self):
        for k in range(1, 6):
            for r in (*life.RATES.values(), F(1)):
                h = life.hitting(k, r)
                for i in range(2*k):
                    p = r+(1-r)*q(i-k)
                    self.assertEqual(h[i], 1+p*h[i+1]+(1-p)*h[max(0, i-1)])
                self.assertEqual(h[-1], 0)
                self.assertGreaterEqual(h[0], 2*k)

    def test_paths(self):
        def exact(s, t, vote):
            if t == l+g+n:
                return F(vote > 0)
            total = F(0)
            for y in (1, -1):
                for force, w in ((True, r if t < l else 0), (False, 1-r if t < l else 1)):
                    if w:
                        j = max(-k, min(k, s+(1 if force else y)))
                        total += q(s*y)*w*exact(j, t+1, vote+(y if t >= l+g else 0))
            return total

        for k in (1, 2):
            for r in (F(0), F(1, 4), F(1)):
                l, g, n = 2, 2, 3
                for s in (-k, 0, k):
                    lo, hi = life.read(k, r, s, l, g, n, 80)
                    self.assertLessEqual(lo, exact(s, 0, 0))
                    self.assertGreaterEqual(hi, exact(s, 0, 0))

    def test_order(self):
        for k in (2, 3):
            values = [life.read(k, F(1, 4), s, 9, 6, 5, 96) for s in range(-k, k+1)]
            for (_, high), (low, _) in zip(values, values[1:]):
                self.assertLess(high, low)
            self.assertEqual(life.read(k, F(1), -k, 2*k, 0, 1, 96),
                             life.read(k, F(0), k, 0, 0, 1, 96))
