import unittest
from fractions import Fraction as F
from . import wire, calendar as c


class CalendarTests(unittest.TestCase):
    def test_padding(self):
        for size in range(1, 7):
            for d in (1, 2, 5):
                seq = c.bursts(size, d)
                self.assertEqual(len(seq), size*(1 << (size-1))*d)
                self.assertEqual(set(c.excursions(seq, size)), {d})
                self.assertEqual(len({seq.count(j) for j in range(size)}), 1)

    def test_arithmetic(self):
        for n in (1, 3):
            for seq in ((0, 0), (1, 0, 1, 0), (1, 1, 1, 1), (F(1, 4),)*12, (F(3, 7),)*10):
                answer = c.exact(n, seq)
                for bits in (32, 96):
                    v, e = c.bound(n, seq, bits)
                    self.assertLessEqual(abs(v-answer), e)
        self.assertEqual(c.exact(3, (0,)*6), F(1, 2))
        self.assertEqual(c.exact(3, (F(1, 4),)*6), wire.accuracy(c.A, F(1, 4), 3, 6, 3))

    def test_all_phases(self):
        for size in (2, 3):
            for i in range(size):
                active = tuple(int(k == i) for k in c.bursts(size, 2))
                self.assertGreaterEqual(c.exact(1, active), c.guarantee(1))

    def test_schedules(self):
        for size, slots, count in ((2, 4, 6), (3, 6, 90), (3, 12, 34650)):
            d = c.search(size, slots//size)
            self.assertEqual(d["calendars"], count)
            self.assertEqual(d["margin"], (slots//size)//(1 << (size-1)))
