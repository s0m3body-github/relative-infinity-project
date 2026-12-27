"""Chosen after the orbit survey. Dense reference and open-set predictions."""
from fractions import Fraction as F
import unittest
from . import handoff as h


class Handoff(unittest.TestCase):
    def test_radius(self):
        r, _ = h.margin()
        self.assertGreater(r, 0)
        self.assertLess(r, F(3, 28))
        for mode in ("positions", "velocity", "both"):
            data = h.cube(mode, F(99, 100))
            self.assertEqual(data["same"], data["total"])

    def test_transfer(self):
        u = h.motion(h.route()[0])
        for kind in ("mixed", "correlated"):
            self.assertAlmostEqual(h.reference(u, kind)["score"], 1.)
        self.assertAlmostEqual(h.reference(u, "mixed", "copy")["score"], .5)
        self.assertAlmostEqual(h.reference(u, "mixed", "flip")["score"], 0.)
        self.assertAlmostEqual(h.reference(u, "mixed", "blank")["score"], .25)

    def test_read(self):
        d = h.pulse()
        self.assertAlmostEqual(d["read"], 1.)
        self.assertAlmostEqual(d["location"], 1.)
        self.assertAlmostEqual(d["back"], 1.)
        self.assertAlmostEqual(h.pulse(noise=.5)["read"], .5)

    def test_route(self):
        self.assertEqual(len(h.route()[0]), 13)
        self.assertEqual(len(h.route(laps=12)[0]), 156)
