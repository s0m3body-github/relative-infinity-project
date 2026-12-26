"""Check preparation and insertion separately on otherwise identical apparatuses."""
from decimal import localcontext
import unittest

from . import pitch


class MatchingTest(unittest.TestCase):
    def test_one_constant_two_uses(self):
        with localcontext() as ctx:
            ctx.prec = 64
            for key in ("bare","half"):
                prediction = pitch.estimate(key)
                k = prediction["coefficients"]
                self.assertEqual(k["both"],0.)
                self.assertAlmostEqual(k["original"],k["source"]+k["preparation"],delta=1e-14)
                self.assertNotEqual(k["source"],0.)
                self.assertNotEqual(k["preparation"],0.)

    def test_static_source_does_not_change_the_flat_pole(self):
        states = {name:pitch.PreparedRing(12,101,name) for name in pitch.VERSIONS}
        for a,b in (("original","source"),("preparation","both")):
            self.assertEqual(states[a].lam,states[b].lam)
            self.assertAlmostEqual(states[a].solve(0.,"half")["odd"],
                                   states[b].solve(0.,"half")["odd"],delta=1e-11)
        self.assertNotEqual(states["source"].lam,states["both"].lam)
