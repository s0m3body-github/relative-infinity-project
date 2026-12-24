"""An external scale must include the actual detector and normalization."""
import unittest
from . import exterior as e


class Exterior(unittest.TestCase):
    def test_optical(self):
        r = dict(optical=1.,observed=.03,se=.02,optical_se_max=.1)
        low,high = e.optical(r,1.)
        self.assertAlmostEqual(low,1-.07/1.2)
        self.assertAlmostEqual(high,1+.01/1.2)
        self.assertLess(low,1.)
        self.assertGreater(high,1.)

    def test_negative_slope(self):
        self.assertEqual(e.window(-2.,-3.,1.),[1.,2.])

    def test_separations(self):
        a,b = e.clearance()
        self.assertGreater(a,1.024)
        self.assertGreater(b,.80)
        self.assertLess(b,1.024)

    def test_preserve_controls(self):
        q = e.hanford(e.SURVEY["geometry-nominal-mid"]["local"])
        self.assertEqual(len(q["readings"]),17)
        self.assertEqual(q["lost_original"],[])
        self.assertLess(e.OLD["lead"]["full"]["prediction"],-4.16)
        self.assertTrue(e.OLD["lead"]["full"]["passed"])
        self.assertEqual(e.SURVEY["geometry-rho-lo"]["miss"],["pair 1 3f"])
