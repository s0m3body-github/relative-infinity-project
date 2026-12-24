"""A position potential must be reversible at equal gap, independent of resolution."""
import numpy as np
import unittest
from . import turn_pairs as p
from .test_turn_archive import Inversion


class Pairs(unittest.TestCase):
    def test_constant(self):
        t = np.arange(408)/4
        g = 20+.1*t-.001*t*t
        q = p.events(t,g,.05,20)
        self.assertAlmostEqual(q["turn"][0],50.)
        self.assertAlmostEqual(q["equal"],100.)
        self.assertAlmostEqual(q["turn"][1],22.5)
        for tag in ("25","50","75"):
            self.assertAlmostEqual(q["levels"][tag]["normalized"],0.,9)
            self.assertAlmostEqual(q["levels"][tag]["asymmetry"],0.,9)

    def test_faster_inbound(self):
        t = np.arange(307)/4
        g = 22.5-.001*(t-50)**2*np.where(t<=50,1,4)
        q = p.events(t,g,.05,20)
        self.assertLess(q["levels"]["50"]["normalized"],-1.4)
        self.assertLess(q["equal"]-2*q["turn"][0],-24.)

    def test_censor(self):
        t = np.arange(270)/4
        q = p.events(t,20+.1*t-.001*t*t,.05,20)
        self.assertIsNone(q["equal"])
        self.assertNotIn("25",q["levels"])

    def test_no_turn(self):
        t = np.arange(100)/4
        self.assertIsNone(p.events(t,20+.01*t,.005,20)["turn"])

    def test_fixed(self):
        for L in (96,192):
            a = p.launch("AB","static",L,8,.01)
            self.assertEqual(a.nu,0.)
            self.assertEqual(a.kap,0.)
