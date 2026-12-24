import unittest

import numpy as np
from . import drift as d
from . import boost


class BeamComparison(unittest.TestCase):
    def test_speeds(self):
        slow, fast = d.instruments(0, 0, 0, 0)
        self.assertAlmostEqual(slow["observed"], -.154, delta=.002)
        self.assertAlmostEqual(slow["sigma"], .267, delta=.003)
        self.assertAlmostEqual(fast["observed"], 1.4745, delta=.001)
        for q in (slow, fast):
            self.assertAlmostEqual(d.shift(q, .01, d.zero(q)), 0., delta=1.e-9)
            x = d.edge(q, 0.)
            self.assertAlmostEqual(d.score(q, x, 0.)["z"], -2., places=9)
        self.assertAlmostEqual(d.seconds(d.edge(fast, 0.)), 2.21484e-29, delta=1.e-34)
        for x in (1.e-4, .001, .01):
            check = boost.laser(x/boost.LI, np.ones(1))
            self.assertAlmostEqual(d.shift(fast, x, 0.), check["predicted"], delta=1.e-5)

    def test_shared_frame(self):
        s, f = d.instruments(0, 0, 0, 0)
        for sign in (-1, 1):
            best = d.bound(s, f, sign, .25)
            self.assertGreater(best["seconds"], d.seconds(d.edge(f, 0.)))
            self.assertAlmostEqual(abs(best["slow"]["z"]), 2., places=8)
            self.assertAlmostEqual(abs(best["fast"]["z"]), 2., places=8)
            for y in np.linspace(-.25, .25, 1001):
                self.assertLessEqual(min(d.edge(s, y), d.edge(f, sign*y)), best["x"]+1.e-14)
        with self.assertRaises(ValueError):
            d.reduce([])
