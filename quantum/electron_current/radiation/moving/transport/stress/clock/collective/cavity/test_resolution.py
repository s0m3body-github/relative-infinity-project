"""Preserve the prospective sign and both records."""
import unittest
from . import resolution as r


class Sign(unittest.TestCase):
    def test_selected(self):
        row = r.evaluate("local-2-576")
        for sample in ("8", "exact"):
            p, q = r.selected(row, sample)
            self.assertGreater(p, .01)
            self.assertLess(q, -.01)
        self.assertFalse(row["flags"])
