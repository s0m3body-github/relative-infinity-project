"""Cross only the last angular channel. No missing or overlapping sectors."""

import unittest
from . import g_shell as w


class Shell(unittest.TestCase):
    def test_atom(self):
        for k, r in [("A", (10, 11, 8, 7)), ("H", (13, 14, 11, 7))]:
            self.assertEqual(w.config(k).counts, r + (4,))
            self.assertEqual(w.config(k, 0).counts, r)
            self.assertEqual(w.config(k).lmax, 112)
            self.assertEqual(w.config(k).bound_radius, 40)
        with self.assertRaises(ValueError):
            w.config("B")

    def test_sectors(self):
        work = [p for stage in ("outside", "upper", "core") for p in w.jobs(stage)]
        self.assertEqual(
            sorted(work), [(k, j) for k in "AH" for j in [0, *range(17, 113)]]
        )
        self.assertTrue(all(j > 32 for k, j in w.jobs("outside")))
