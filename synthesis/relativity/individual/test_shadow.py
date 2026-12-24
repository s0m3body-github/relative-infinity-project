"""Test the priors separately. Altering a bound must invalidate the match."""
from copy import deepcopy
from fractions import Fraction as F
import unittest

from . import shadow as s


class Calibration(unittest.TestCase):
    def test_require_the_whole_measurement(self):
        old,new = s.reports("ideal")
        self.assertTrue(s.comparable(old,new))
        for key in ("credible68_low","credible68_high","observed","standard"):
            wrong = deepcopy(new)
            wrong["comparison"]["points"][0][key] += .001
            self.assertFalse(s.comparable(old,wrong))
        broken = deepcopy(new)
        broken["comparison"]["points"].pop()
        self.assertFalse(s.comparable(old,broken))
        wrong = deepcopy(old)
        wrong["criterion"] = "One of two is sufficient"
        self.assertFalse(s.comparable(wrong,new))

    def test_signed_controls(self):
        data = s.compare("ideal")
        self.assertEqual(data["universal"]["inside"],[False,True])
        self.assertEqual(data["alternating"]["inside"],[True,True])
        self.assertEqual(data["grouped"]["inside"],[False,True])
        self.assertEqual(data["standard"]["inside"],[True,True])
        self.assertEqual(data["alternating"]["all_calibrations"],15)

    def test_radial_grid(self):
        self.assertEqual(s.squared(F(3,2)),1)
        self.assertEqual(s.sample(2,F(0)),1)
        self.assertGreater(s.sample(1,F(0)),F(101,100)**2)
        for n in (1,2,3,4,8,16):
            lo,hi = s.bracket(n)
            self.assertTrue(1<lo<=hi and hi-lo<F(1,10**18))
            self.assertTrue(all(s.sample(n,F(k,17))<=hi for k in range(17)))
