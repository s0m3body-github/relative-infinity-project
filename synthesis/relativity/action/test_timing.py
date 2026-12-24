import unittest
import numpy as np
from . import timing as t, figure as f
from ..double import orbit as o


class Timing(unittest.TestCase):
    def test_paper(self):
        self.assertEqual(len(f.read()), 3)
        for level in range(3):
            lo, hi = f.interval(12.60889, level)
            self.assertLess(lo, 383.997)
            self.assertGreater(hi, 384.045)
            self.assertLess(hi, 384.41)
        self.assertGreater(f.interval(0, 0)[0], 383.997)
        self.assertLess(f.interval(0, 1)[0], 383.997)
        self.assertEqual(f.interval(100, 1), None)

    def test_replay(self):
        old = o.solve(1.28)
        inv = t.orbit(1.28, "reference", **o.controls("kramer"))
        for k in (
            "b",
            "x",
            "advance",
            "drag",
            "spin",
            "gamma",
            "range",
            "quadrupole",
            "mass_a",
            "mass_b",
            "second",
        ):
            self.assertAlmostEqual(old[k], inv[k], delta=1e-10)
        self.assertAlmostEqual(inv["theta"], 12.60889, delta=0.00005)
        self.assertAlmostEqual(inv["loss"] / 1.28, 0.000023, delta=0.0000005)
        self.assertGreater(
            t.orbit(1.28, "alternate", **o.controls("kramer"))["second"], inv["second"]
        )

    def test_empty_corner(self):
        p = t.packet("stress", "uniform", 140, size=512)
        self.assertGreater(p["models"]["first"]["empty"], 0)
        self.assertEqual(p["models"]["alternate"]["empty"], 0)

    def test_controls(self):
        b = t.leading_box()
        self.assertTrue(b["relative"][0] < 16.899323 < b["relative"][1])
        self.assertGreater(b["instant"][0], 16.899323)
        self.assertGreater(b["linear"][0], 16.899323)
        self.assertLess(b["external"][1], 16.899323)

    def test_coupled(self):
        p = t.packet("stress", "smooth", 120, size=512)
        for name, d in p["models"].items():
            self.assertEqual(d["count"], 129)
            self.assertEqual(d["joint95"], 129)
            self.assertTrue(d["blind"][1] < 2.9)
        with self.assertRaises(ValueError):
            t.reduce([])
