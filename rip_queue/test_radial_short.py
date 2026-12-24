"""Small-angle robustness and geometry of the common analyser."""

import numpy as np
from flint import arb, ctx
import unittest
from . import radial_short as a


class Short(unittest.TestCase):
    def test_offsets(self):
        with ctx.workprec(196):
            w = a.ray(arb("20.1"), arb("39.8"))
            self.assertGreater(w["radius"], 0)
            self.assertLess(w["radius"], 10)
            for theta, goal in ((20, 20.1), (40, 39.8)):
                x = np.cos(np.deg2rad(w["tilt"])) * np.cos(
                    np.deg2rad(theta + w["azimuth"])
                )
                self.assertAlmostEqual(np.rad2deg(np.arccos(x)), goal, places=11)

    def test_control(self):
        t = a.study()
        self.assertGreater(t["in_plane"], 0)
        self.assertGreater(t["certified"], 1.0)
        self.assertLess(t["upper"] - t["certified"], 0.005)
