"""Predictions for the signed two-level static metric intervention."""
import unittest
from .interval import field, combine


class IntervalTest(unittest.TestCase):
    def test_signed_sum(self):
        parts = [field(source, 12, 128, j) for source in ("lapse", "strain", "both")
                 for j in (99, 101)]
        a, b, joint = (combine(*parts[i:i+2]) for i in (0, 2, 4))
        self.assertAlmostEqual(a["slope"]+b["slope"], joint["slope"], delta=1e-6)
        self.assertGreater(a["gap"], 0)

    def test_missing_contact_is_large(self):
        a = combine(*(field("frozen", 12, 128, j) for j in (99, 101)))
        self.assertGreater(abs(a["slope"]), 1e-4)
