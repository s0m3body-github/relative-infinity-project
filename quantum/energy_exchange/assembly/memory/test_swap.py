"""An entering and exiting visitor should undo its own imprint in isolation."""
import unittest
import numpy as np
from . import swap as s
from .. import collision as c
from .. import phase as p


class Swaps(unittest.TestCase):
    def test_isolated(self):
        for u in (-2., 0.):
            self.assertLess(s.single(16, u), 1e-11)

    def test_physical(self):
        for u in (-2., 0.):
            for motion in (0., .1):
                self.assertLess(s.explicit(8, u, motion), 1e-10)

    def test_commuting_control(self):
        a = s.launch(64, 5, .55, .075, 0., 0)[0]
        self.assertLess(s.control(a, -2., 2.), 1e-10)

    def test_support(self):
        a, prep = s.launch(96, 12, .55, .075, 0., 0)
        self.assertLess(prep["removed_contact"], 1e-20)
        self.assertLess(prep["forbidden"], 1e-20)
        self.assertLess(c.norm2(a-a.T), 1e-22)
        self.assertAlmostEqual(c.norm2(a-p.reflect(a)), 2.)

    def test_even_and_odd(self):
        a = s.trial(128, 12, .55, .075, 0., reverse=True)
        self.assertFalse(a["flags"])
        self.assertGreater(a["even"][-1]["decoded"], 1e-8)
        self.assertLess(a["odd"][-1]["decoded"], 1e-20)
