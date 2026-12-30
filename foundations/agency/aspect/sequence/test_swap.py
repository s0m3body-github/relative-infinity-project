import unittest
from fractions import Fraction as F
from . import swap as s


class ExchangeTests(unittest.TestCase):
    def test_short_cut(self):
        for config in s.EXAMPLES.values():
            for n, m in ((0, 3), (2, 0), (1, 1), (2, 2), (3, 1)):
                d = s.exhaust(config, n, m)
                self.assertEqual(d["ordinary"], 0)
                self.assertEqual(d["unlabelled"], 0)
                self.assertEqual(d["crossed"], s.prediction(config, n, m))

    def test_two_probes(self):
        params = (F(1, 8), F(7, 8), F(1, 2))
        self.assertEqual(s.prediction(params, 1, 1), F(9, 32))
        self.assertEqual(s.prediction((F(0), F(1), F(1, 2)), 3, 4), F(1, 2))

    def test_clock(self):
        for a, b, _ in s.EXAMPLES.values():
            ref = [s.distance(a, b, j) for j in range(10)]
            self.assertEqual(s.walk(a, b, 9), ref)
            self.assertTrue(all(x+z <= 2*y for x, y, z in zip(ref, ref[1:], ref[2:])))

    def test_full_path(self):
        for a, b, w in s.EXAMPLES.values():
            for word in s.words(5):
                self.assertEqual(s.mass(a, b, w, word), s.emit(a, b, w, "", word))
