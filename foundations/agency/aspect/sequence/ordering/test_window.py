from fractions import Fraction as F
import unittest
from . import window as w


class WindowTests(unittest.TestCase):
    def test_extreme(self):
        for size in (1, 17, 31):
            for j in (0, 32):
                data = w.compare(size, j)
                self.assertEqual(data["tag"], F(1, 2))
                self.assertEqual(data["blind"], F(1, 2))

    def test_order(self):
        for n in range(2, 8):
            for k in range(1, n):
                for j in range(n+1):
                    self.assertEqual(w.exhaust(n, k, j), w.response(k, j, w.FAIR, n))

    def test_minimum(self):
        self.assertLess(w.visible(16), w.TARGET)
        self.assertGreater(w.visible(17), w.TARGET)
        for k in (3, 10, 17, 24):
            self.assertLessEqual(max(w.response(k, j, w.RATE) for j in range(33)), w.ack(k))

    def test_tag(self):
        for j in (3, 10, 13, 14):
            row = w.compare(17, j)
            self.assertEqual(row["tag"], row["full"])
            self.assertGreater(row["tag"], F(1, 2))
