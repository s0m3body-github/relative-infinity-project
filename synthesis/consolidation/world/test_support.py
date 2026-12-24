"""Delay choices can disappear from a verdict while altering a signed rate."""
import unittest
from . import support as s


class Support(unittest.TestCase):
    def test_equal_arms_saturate_only_the_variance_bound(self):
        for case in s.CASES:
            orbit = s.central(case)
            x = s.sweep(orbit,4096)
            self.assertAlmostEqual(x["two"],orbit.power_ratio(),places=11)
            self.assertLess(x["two"],1.)
            self.assertGreater(x["minimum"],s.guarantee(case)["floor"])
            self.assertAlmostEqual(x["single"],1.,places=11)

    def test_adverse_input_violates_support(self):
        for case in s.old.NAMES:
            b = s.old.entry(case,"calibrated")
            self.assertGreater(b["seconds"],s.central(case).period)
            self.assertEqual(s.r.archive("crossing")["results"][b["case"]]["forward"]["outcome"],"miss")

    def test_all_supported(self):
        for name in s.CASES:
            self.assertTrue(s.guarantee(name)["inside"])
