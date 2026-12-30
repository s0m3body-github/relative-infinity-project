from fractions import Fraction as F
import unittest
from . import cut


class CutTests(unittest.TestCase):
    def test_sizes(self):
        for d in range(1, 5):
            n = sum(1 for _ in cut.tables(d))
            self.assertEqual(n, 0 if d == 1 else (d*(d-1))**2 * 2**(2*d-4))

    def test_no_intervention(self):
        for machine in (cut.STRAIGHT, cut.CROSSED, cut.THREE):
            for r in cut.RATES.values():
                self.assertEqual(cut.propagate(machine, r, (0,)*7), F(1, 2))
        for d in range(2, 5):
            for enc, dec in cut.tables(d):
                for t in (0, 1):
                    for y in (0, 1):
                        self.assertEqual(dec[2*enc[2*t+y]+y], t)

    def test_limits(self):
        for r in cut.RATES.values():
            for n in (1, 3, 6, 32):
                self.assertEqual(cut.propagate(cut.STRAIGHT, r, (1,)*n), cut.HALF)
                for machine, d in ((cut.CROSSED, 2), (cut.THREE, 3)):
                    self.assertEqual(cut.propagate(machine, r, (1,)*n), cut.ceiling(r, n, d))
                    self.assertEqual(1-cut.propagate(machine, r, (-1,)*n), cut.ceiling(r, n, d))

    def test_word_check(self):
        for machine in (cut.STRAIGHT, cut.CROSSED, cut.THREE):
            for r in cut.RATES.values():
                for length in (0, 1, 3):
                    self.assertEqual(cut.paths(machine, r, length, 3),
                                     cut.audit(machine, r, length, 3))

    def test_feedback(self):
        r = F(1, 4)
        self.assertGreater(cut.monitor(r, 9, 32), cut.B)
        self.assertEqual(cut.monitor(F(0), 9, 32), F(1, 2))
        self.assertLess(cut.monitor(r, 9, 32, wrong=True), F(1, 2))
        self.assertEqual(cut.monitor(r, 9, 0), F(1, 2))
