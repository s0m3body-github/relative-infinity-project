"""One-sector substitution must preserve an unchanged g calculation."""

import unittest
from . import radial_probe as q


class Probe(unittest.TestCase):
    def test_anchor(self):
        t = q.r.load("H", 4)
        v = q.six(t, q.r.wave("H", 4, 54.4, 6))
        self.assertAlmostEqual(
            v["ratio"], t[0]["tests"][q.r.NAME]["prediction"][61], places=11
        )
        self.assertAlmostEqual(v["raw"], 0.23237633, places=7)
