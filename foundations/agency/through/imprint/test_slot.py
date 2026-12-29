from unittest import TestCase
from math import pi
from .slot import check, timing, arbitrary, history


class Slot(TestCase):
    def test_strong(self):
        row = check(0)
        self.assertAlmostEqual(row["knowledge"],1.)
        self.assertAlmostEqual(row["later"],0.)
        self.assertAlmostEqual(row["raw"],.5)
        self.assertAlmostEqual(row["basis"],1.)
        self.assertAlmostEqual(row["unread"],.5)
        self.assertAlmostEqual(row["joint_reverse"],1.)
        self.assertAlmostEqual(row["protected"],.5)

    def test_blank(self):
        row = check(pi/2)
        self.assertAlmostEqual(row["knowledge"],0.)
        self.assertAlmostEqual(row["later"],1.)
        self.assertAlmostEqual(row["unread"],1.)

    def test_general(self):
        self.assertLess(arbitrary(15,3,7)["gap"],1e-12)

    def test_arrival(self):
        self.assertFalse(timing(4,3,6))
        self.assertTrue(timing(4,3,7))
        self.assertFalse(history(2,1)["flags"])
