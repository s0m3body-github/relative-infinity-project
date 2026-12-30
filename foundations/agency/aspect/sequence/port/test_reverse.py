from fractions import Fraction as F
import unittest

from . import reverse as rev
from . import calendar as c


class ReversalTests(unittest.TestCase):
    def test_schedule(self):
        for size in (8, 12):
            for n in rev.LENGTHS:
                seq = rev.reverse_order(n, size)
                self.assertEqual(len(seq), 8*n*size)
                d = 2*n
                expected = [d, d, d, d if size == 8 else d+2]
                self.assertEqual(c.excursions(seq[::-1], 4), expected)
                for phase in range(4):
                    self.assertEqual(seq.count(phase), 2*n*size)
                    rev.timing(tuple(int(j == phase) for j in seq), size)

    def test_short(self):
        for n in (1, 3):
            for pattern in ((0, 0), (0, 1), (1, 0), (1, 1), (1, 0, 1)):
                known = rev.overlap(n, pattern, 72)
                best = rev.best(n, pattern)
                self.assertLessEqual(c.exact(n, pattern), best)
                self.assertLessEqual(best, 1-known/2)
        self.assertEqual(rev.best(1, (0, 0)), F(1, 2))

    def test_certificate(self):
        for size, base in ((8, F(9, 10)), (12, F(3, 4))):
            i, j = rev.SLOPES[size]
            u = (1-c.A)*base+c.A/base
            self.assertLess(u**(j-i), base**i)
