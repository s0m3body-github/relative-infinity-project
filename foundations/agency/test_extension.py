from unittest import TestCase
import numpy as np
from . import extension as e
from . import loop


class Echo(TestCase):
    def test_endpoints(self):
        for h, f in ((1, .5), (0, .75), (-1, 1)):
            u = e.unitary(h)
            for early in (False, True):
                z = e.perform(u, .5, 0, 1, early)
                self.assertAlmostEqual(z["F"], f if early else 1)
                self.assertAlmostEqual(z["blank"], .5)
                self.assertAlmostEqual(z["joint"], .5)
                self.assertAlmostEqual(e.perform(u, .5, 1, 1, early, False)["joint"], 1)

    def test_quadrature(self):
        for c in (0, 1):
            t = e.perform(e.unitary(1j), .5, c, 0, True)
            self.assertAlmostEqual(t["fringe"][1], c-.5)

    def test_preserve_failures(self):
        for side in ("out", "back"):
            for name in ("minus","phase","mask"):
                row = loop.trial(0, 1, True, cut=side, method=name)
                self.assertAlmostEqual(row["return"], 1.)
                self.assertAlmostEqual(row["blank"], .5)

    def test_bad_preparation(self):
        self.assertGreater(e.channel_error(e.unitary(1) @ np.eye(8)[[0,4,2,3,1,5,6,7]]), .1)
        with self.assertRaises(ValueError):
            e.unitary(1.001)
