"""Fix the crossed inputs before solving the selected sectors."""

import unittest
from . import bridge_wave as w
from . import transit_basis as tb


class Wave(unittest.TestCase):
    def test_rectangle(self):
        a, b = [tb.config(n, "p2").counts for n in (34, 36)]
        self.assertEqual(w.counts("A"), a)
        self.assertEqual(w.counts("B"), b)
        self.assertEqual(w.counts("L"), a[:3])
        self.assertEqual(w.counts("H"), b + a[3:])
        for label in "ABLH":
            cfg = w.config(label)
            self.assertEqual(
                (cfg.bound_shell, cfg.bound_radius, cfg.inner, cfg.lmax),
                (3, 40, 28, 112),
            )
        with self.assertRaises(ValueError):
            w.counts("N/A")

    def test_splits(self):
        self.assertEqual(sorted(w.SPLIT[1] + w.SPLIT[2]), list(range(4, 10)))
        self.assertEqual(w.SPLIT[1][0], 6)
