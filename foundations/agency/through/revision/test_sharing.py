import unittest
from math import sqrt
from . import sharing as s


class SharedReading(unittest.TestCase):
    def test_two(self):
        self.assertAlmostEqual(s.independent(2), 1+sqrt(2))
        self.assertLess(s.independent(2), 2.5)
        self.assertAlmostEqual(s.game(4,4), 2.)
        self.assertAlmostEqual(s.game(8,0), sqrt(8))

    def test_signed_counts(self):
        for n in range(2, 8):
            for a in range(n+1):
                s.exhaust(a,n-a)

    def test_matched_triples(self):
        z = s.eight()
        self.assertLess(z["low"], 2.5)
        self.assertGreater(z["high"], 2.5)
        self.assertLess(z["high_noisy"],2.5)

    def test_copy(self):
        for n in (2,3,7):
            self.assertAlmostEqual(s.broadcast(n).get("score"), s.independent(n))
