from unittest import TestCase
from . import common_power as m


class Power(TestCase):
    def test_jitter_bounds(self):
        for a,b in [(0,1),(1,0)]:
            lo,hi = m.weights(a,b,.5,.05)
            self.assertAlmostEqual(lo,.4)
            self.assertAlmostEqual(hi,.6)
        self.assertEqual(m.weights(1.,1.,1.,.05),(0.,1.))
        self.assertGreater(m.weights(1.,1.,.51,.05)[0],1)

    def test_known_comparisons(self):
        for offset,expected in [(0,True),("printed",False)]:
            row = m.point(offset)
            self.assertEqual(row["joint"],expected)
            self.assertFalse(row["flags"])
            self.assertLess(row["rms"],.05)
            self.assertEqual(len(row["power_residuals"]),41)
