"""Keep shared normalization and restricted timing tests distinct from parity."""

import unittest
from . import causal_calibration as c


class Calibration(unittest.TestCase):
    def test_exact_selection(self):
        for k in ("34", "36-p2", "34-0.01", "34-p2-54.3943"):
            for i in [0, 15, 43, 105]:
                self.assertTrue(c.absolute(f"{k}/{i}:lower"))
            for i in [44, 65, 81, 96]:
                self.assertFalse(c.absolute(f"{k}/{i}:upper"))
        for k in ("34-50/0", "36-100/15", "spin/0", "34/n3/0"):
            self.assertFalse(c.absolute(k + ":lower"))

    def test_extrema(self):
        t = c.cb.off.snap.read(c.ROOT / "calibration.json")["tests"]
        for n, panels in [(694, 6), (950, 10), (1718, 22)]:
            for tag, removed in [("relative", 24), ("original", 1)]:
                lo, hi = [t[f"{n}/{tag}/{s}"] for s in (-1, 1)]
                self.assertEqual(lo["kept"], n - panels * removed)
                self.assertLessEqual(lo["bound"], lo["estimate"] + 1.0e-10)
                self.assertLessEqual(hi["estimate"], hi["bound"] + 1.0e-10)
                self.assertLess(lo["bound"], hi["bound"])
                for x in (lo, hi):
                    self.assertLess(abs(x["bound"] - x["estimate"]), 1.0e-7)
                    self.assertFalse(any("/105:" in k for k, w in x["dual"]))
                    if tag == "relative":
                        self.assertFalse(any(c.absolute(k) for k, w in x["dual"]))
            self.assertLessEqual(
                t[f"{n}/relative/-1"]["bound"], t[f"{n}/original/-1"]["bound"] + 1.0e-8
            )
            self.assertGreaterEqual(
                t[f"{n}/relative/1"]["bound"], t[f"{n}/original/1"]["bound"] - 1.0e-8
            )
        self.assertAlmostEqual(t["1718/original/1"]["bound"], 2.531907912, places=7)
