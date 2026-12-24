"""A shared scale diagnostic and tests for target dependence."""

import unittest
from . import causal_targets as m


class Targets(unittest.TestCase):
    def test_difference_sign(self):
        for x, y in [(3.1, 3.0), (2.3, 2.4)]:
            obj = m.difference(x, y)
            self.assertLessEqual(obj, x - y)
            self.assertAlmostEqual(obj, x - y)

    def test_projections(self):
        d = m.cb.off.snap.read(m.ROOT / "targets.json")
        self.assertEqual(len(d["differences"]), 6)
        self.assertEqual(set(d["shared"]), {"950/james", "950/williams", "1718/james"})
        for t in d["differences"].values():
            self.assertAlmostEqual(t["lower"], t["estimate"], places=7)
            self.assertFalse(any("/105:" in k for k, w in t["dual"]))
        for key, t in d["shared"].items():
            n, name = key.split("/")
            self.assertEqual(len(t["predictions"]), 22 if n == "1718" else 10)
            lo, hi = m.cb.pref.edges(name)
            self.assertGreater(t["margin"], 0.0)
            self.assertTrue(all(lo < v < hi for v in t["predictions"].values()))

    def test_integer_separation(self):
        from fractions import Fraction

        d = m.cb.off.snap.read(m.ROOT / "integer.json")["tests"]
        self.assertEqual(len(d), 18)
        for t in d.values():
            self.assertLess(Fraction(t["largest"]), 0)
        self.assertGreater(d["calibration/1718/original/-1"]["floor"], 2.49)
        self.assertLess(d["calibration/1718/relative/1"]["ceiling"], 2.55)
