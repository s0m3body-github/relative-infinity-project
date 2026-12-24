"""Recheck both previously ill-conditioned regions and retain old thresholds."""
import unittest
from . import collective_checks as c
from .test_second_scale import Second
from .test_sharing import Sharing


class Checks(unittest.TestCase):
    def test_small(self):
        q = c.trial("seed_XY_strong_small_2048_base")
        self.assertLess(q["stress_error"],1.e-4)
        self.assertLess(q["tail"],1.e-5)
        self.assertGreater(q["contrast"],0.)

    def test_far(self):
        q = c.trial("scale_S_256_weak_full_fine")
        self.assertLess(abs(q["tail"]-q["charge"]),3.e-7)
