from unittest import TestCase
from math import sqrt
from . import bridge


class Memory(TestCase):
    def test_limit(self):
        for n in (1,2,3):
            self.assertLess(bridge.same(n)["error"],1e-10)
        self.assertEqual(bridge.same(4)["rank"],4)

    def test_restricted(self):
        for f in (0.,.1,.5,1.):
            r = bridge.play(f,1.,1.,f)
            self.assertAlmostEqual(r["score"],.5+sqrt(1+f*f)/4)
            self.assertAlmostEqual(r["linear"],1+f)
            self.assertAlmostEqual(r["both"],.5+sqrt(2)/4)
