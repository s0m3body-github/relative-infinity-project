import unittest
from fractions import Fraction as F
from . import challenge as h


class ChallengeTests(unittest.TestCase):
    def test_blind(self):
        for gap in (0, 1, 4):
            d = h.traces(3, (0, F(1, 2), 1), 3, gap)
            self.assertEqual(d["blind"], 0)
            self.assertEqual(d["spoof"], 0)
            self.assertEqual(d["error"], h.traces(3, (0, F(1, 2), 1), 3, 0)["error"])
            self.assertGreater(d["witness"], 0)

    def test_no_return(self):
        self.assertEqual(h.traces(1, (0, 0), 3, 2)["error"], F(1, 2))

    def test_short(self):
        for n in (1, 3):
            for seq in ((1, 1, 0, 0), (0, 1), (F(1, 4),)*8):
                for command in (-1, 1):
                    x, e = h.bound(n, seq, command)
                    self.assertLessEqual(abs(x-h.exact(n, seq, command, 0)), e)

    def test_reset(self):
        self.assertEqual(h.reset(F(0), 10), F(1, 2))
        self.assertEqual(h.reset(F(1), 1), F(41, 64))
        self.assertGreater(h.reset(F(1, 4), 16), h.reset(F(1, 4), 1))
