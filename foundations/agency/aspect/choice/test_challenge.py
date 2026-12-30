import unittest
from . import challenge as c
from . import study as s


class Audit(unittest.TestCase):
    def test_ranges(self):
        for x in (0, 5, 49.9, 50, 60, 100):
            for y in (0, 10, 50, 70, 100):
                for a, b in ((x, y), (x, None), (None, y), (None, None)):
                    lo, hi = c.possible(a, b)
                    self.assertLessEqual(lo, s.change(x, y))
                    self.assertGreaterEqual(hi, s.change(x, y))

    def test_assignments(self):
        for name, unknown, n in zip(s.NAMES, (3, 2), (140, 232)):
            data = s.load(name)
            row = c.completions(data, "T3")
            self.assertEqual(row["assignments"], 2**unknown)
            self.assertEqual(row["manipulated"], 2*n)
            self.assertEqual(row["primary_span"][0], row["primary_span"][1])

    def test_inversion(self):
        self.assertEqual(c.threshold(([20, 20], [10, 10]), (.6, .5)), 0)
        self.assertIsNone(c.threshold(([0, 0], [20, 20]), (.6, .5)))
        self.assertAlmostEqual(c.threshold(([1, 5], [2, 6]), (.5, .5)), .1)
