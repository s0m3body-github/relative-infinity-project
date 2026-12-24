"""Specify the zero-field, orientation and exclusion controls before choosing a rule."""
import unittest
import numpy as np
from . import geometry as g


class Geometry(unittest.TestCase):
    def test_plane(self):
        points = g.sample(67)
        R,k,t,d,b,s = g.read(points, "plane", .88, 32, 4)
        self.assertLess(float(np.max(abs(R))), 1.e-10)
        self.assertLess(float(np.max(abs(d))), 1.e-12)
        self.assertLess(float(np.max(s)), 1.)

    def test_line_cannot_measure_common_scale(self):
        r = g.run("line", "55", "4", "256", 128)
        self.assertIsNone(r["fit"])
        self.assertLess(r["errors"]["same"]["energy"], 1e-8)
        self.assertGreater(r["errors"]["no_trace"]["momentum"], .3)

    def test_crossed_and_reversed(self):
        for profile in ("cross", "twist", "oblique"):
            r = g.run(profile, "55", "4", "256", 128)
            self.assertLess(r["reverse"], 1.e-9)
            self.assertLess(max(abs(v-1) for v in r["fit"]), 3.e-4)
            self.assertGreater(r["errors"]["soft"]["energy"], .15)
            self.assertGreater(r["errors"]["positive"]["momentum"], .9)
            self.assertLess(r["errors"]["same"]["momentum"], 3.e-4)

    def test_order(self):
        for order in ("2","4"):
            def error(n):
                e = g.run("cross", "55", order, n, 167)["errors"]["same"]
                return e["energy"]+e["momentum"]
            self.assertLess(error("128"), error("64")/(1.7**int(order)))
