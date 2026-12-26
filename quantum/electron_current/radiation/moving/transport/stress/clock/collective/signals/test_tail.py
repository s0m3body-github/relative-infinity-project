"""A larger bandwidth must preserve the fast failure and reconcile the energy."""
import unittest
from . import tail


class Resolution(unittest.TestCase):
    def test_tail(self):
        for tau in (2, 32, 128):
            for mode in ("cosine", "smooth"):
                self.assertLess(tail.allowance(mode, tau, 128), tail.allowance(mode, tau, 64))
        self.assertLess(tail.allowance("smooth", 2, 64), tail.allowance("cosine", 2, 64))

    def test_long_rise(self):
        row = tail.evaluate("internal-0-128-64")
        self.assertFalse(row["flags"])
        c, s = [row["arms"][m] for m in ("cosine", "smooth")]
        self.assertGreater(s["massless"], c["massless"])
        self.assertLess(s["massive"], c["massive"])
        self.assertLess(s["tail"], 1e-8)
