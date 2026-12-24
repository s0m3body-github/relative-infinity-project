"""One-factor continuum refinements with unchanged bound support."""

import unittest
from . import transit_basis as tb


class Basis(unittest.TestCase):
    def test_isolate(self):
        for n in (34, 36):
            orig = tb.config(n, "base")
            self.assertEqual(orig.bound_radius, 40)
            for k, inc in [("p1", 1), ("p2", 2)]:
                other = tb.config(n, k)
                self.assertEqual(
                    [q - p for p, q in zip(orig.counts, other.counts, strict=True)],
                    [0, inc] + [0] * (len(orig.counts) - 2),
                )
        self.assertEqual(tb.config(36, "f7").counts, (13, 12, 11, 7))
        self.assertEqual(tb.config(34, "f0").counts, (10, 9, 8))
        self.assertEqual(len(set(tb.tasks())), len(tb.tasks()))
        self.assertTrue(all(j == 13 for n, k, e, j in tb.tasks()))
        with self.assertRaises(ValueError):
            tb.config(36, "f0")
