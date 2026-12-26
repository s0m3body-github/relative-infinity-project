"""The original interval failure must survive separation of the two errors."""
import unittest
from . import refine


class PitchTests(unittest.TestCase):
    def test_derivative_at_fixed_pitch(self):
        q = refine.transfer("left")
        first = refine.derivative(q, 96, 4)
        self.assertAlmostEqual(first["gap"], .0007142298307194483, delta=1e-11)
        self.assertGreater(abs(first["half"]-.1696218941589229), .001)
        self.assertAlmostEqual(first["half"], refine.derivative(q, 96, 8)["half"], delta=1e-7)
        self.assertAlmostEqual(refine.derivative(q, 1536, 4)["half"], .1696218941589229,
                               delta=1e-4)

    def test_resolved_transfer(self):
        r = refine.derivative(refine.transfer("mid"), 1536, 4)
        self.assertLess(abs(r["half"]), .0001)
        self.assertGreater(abs(r["bare"]-r["half"]), .001)
