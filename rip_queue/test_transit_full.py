"""One orbital space throughout a whole hydrogen calculation."""

import unittest
from . import transit_full as f


class Full(unittest.TestCase):
    def test_cells(self):
        cases = f.cases()
        self.assertEqual(len(cases), 12)
        self.assertEqual(len(set(cases)), 12)
        for n in (34, 36):
            for key in ("p1", "p2"):
                self.assertEqual(
                    {e for m, k, e in cases if (m, k) == (n, key)},
                    {54.4, 54.3943, 54.3944},
                )
        self.assertEqual(cases[0], (36, "p1", 54.4))
        for t in cases:
            waves = f.waves(*t)
            self.assertEqual(sorted(waves), list(range(113)))
            self.assertEqual(waves[0], 13)
            for j in waves:
                self.assertEqual(f.packet(j), 1 <= j <= 16)
        with self.assertRaises(ValueError):
            f.waves(36, "s1", 54.4)
