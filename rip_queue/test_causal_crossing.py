"""Recheck each minimum on the same restricted set of dynamic point events."""

import unittest
from . import causal_crossing as cc


class Crossing(unittest.TestCase):
    def test_population(self):
        t = cc.cb.off.snap.read(cc.ROOT / "crossing.json")
        self.assertEqual(len(t["groups"]["point"]), 16)
        self.assertEqual(len(t["groups"]["crossing"]), 8)
        prior = cc.cb.off.snap.read(cc.ROOT / "bounds.json")["tests"]
        self.assertLess(prior["pulse/0.25/williams/950"]["proof"]["maximum"], 0)
        for w in [0.0, 0.02, 0.05]:
            for key, group in t["groups"].items():
                row = t["tests"][f"{w}/{key}"]
                if key == "point":
                    self.assertGreater(row["lower"], 0.0)
                self.assertAlmostEqual(row["lower"], row["estimate"], places=7)
                self.assertAlmostEqual(
                    row["estimate"],
                    sum(v for i, v in row["trial"] if i in group),
                    places=7,
                )
                self.assertTrue(
                    all(
                        i < 17257 or i >= 70989 or i in t["groups"]["point"]
                        for i, v in row["trial"]
                    )
                )
            self.assertLessEqual(
                t["tests"][f"{w}/crossing"]["lower"],
                t["tests"][f"{w}/point"]["lower"] + 1.0e-7,
            )
        self.assertGreaterEqual(t["tests"]["0.0/crossing"]["lower"], 0.00316)
