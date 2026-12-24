"""Re-use the whole frozen distribution on fresh beams and orbital controls."""

import unittest
from . import coherence_predict as q


class Forecast(unittest.TestCase):
    def test_schedule(self):
        for n in (0, 34, 36):
            cases = q.schedule(n)
            self.assertEqual(len(set(cases)), 12)
            for i, k, e in cases:
                self.assertEqual(len(set(q.paths(q.Path("."), i, k, e))), 113)
                if n:
                    self.assertEqual((i, k), (n, "base"))
                else:
                    self.assertIn(k, ("p1", "p2"))

    def test_frozen(self):
        for w in [[(0, 0.8)], [(0, 1.1), (1, -0.1)], [(1, 1.0)]]:
            with self.assertRaises(ValueError):
                q.validate([1], w)
