"""When a tighter plotted endpoint changes the original trial, retain the adverse score."""

import unittest
from . import g_native as g


class Tighter(unittest.TestCase):
    def test_native(self):
        y = g.old()
        self.assertLess(y, 1.25 * g.marks.edge())
        self.assertGreater(y, 1.25 * g.marks.native()["edge"])
        self.assertTrue(g.upper("atom-H/n3/17:upper"))
        self.assertFalse(g.upper("atom-H/17:upper"))
        self.assertFalse(g.upper("34/n3/17:lower"))

    def test_stricter_replay(self):
        r = g.g.tab.rec.read(g.ROOT / "native.json")
        self.assertEqual(r["strict_original"]["count"], 2053)
        self.assertGreater(r["ratio"], 0.464)
        self.assertEqual(len(r["tighter"]), 6)
        self.assertLess(max(r["tighter"].values()), r["level"] * r["edge"])
