"""An instrument upgrade must still expose the old empty-sample bias."""
import unittest
from math import sqrt
import numpy as np
from simulator.present.field import reference
from .shape import independent, width, witnessed
from .radar import fit


class Witness(unittest.TestCase):
    def test_blind(self):
        for a in (.28, .3, .4, .45):
            for u in (1., .9):
                high = reference(0., u, a)["threshold"]
                for v in (0., -.6, .3):
                    span = sqrt(u*u-v*v)
                    low_w, high_w = [width(a, span, r) for r in (high/2, high)]
                    z = independent(v, high, low_w, high_w)
                    self.assertAlmostEqual(z["u"], u)
                    self.assertAlmostEqual(z["a"], a)
                    self.assertAlmostEqual(z["rate"], sqrt(1-a*a)*span/u)
                    self.assertAlmostEqual(high_w, reference(v, u, a)["width"])
        self.assertIsNone(independent(0, .1, 4, 5))

    def test_sharp_edge(self):
        n = 8
        data = []
        prev = np.zeros(257, dtype=complex)
        prev[112:144] = 1
        for tick in range(321):
            now = prev*np.exp(.7j/n)
            data.extend(witnessed(prev, now, .5, tick, n))
            prev = now
        panel = fit(data, 2, 38)
        self.assertAlmostEqual(panel["width"], 4.)
        self.assertAlmostEqual(panel["rate"], .7)
        self.assertAlmostEqual(panel["v"], 0.)
