from unittest import TestCase
from . import meter as m, access as a


class Meter(TestCase):
    def test_single(self):
        for axis in "XYZ":
            row = m.check(1,axis,((11,axis),))
            self.assertFalse(row["flags"])
            self.assertAlmostEqual(row["coherent"],1)
            self.assertAlmostEqual(row["bell"],.5)
            self.assertAlmostEqual(row["mixed"],1)

    def test_no_touch(self):
        self.assertAlmostEqual(m.contrast(2,"X",()),0)
        for t in range(1,11):
            for axis in "XYZ":
                self.assertAlmostEqual(m.contrast(2,"X",((t,axis),)),0)

    def test_repeated(self):
        for site in (2,3):
            seq = a.solve(site,tuple(range(1,11)),"X")
            if seq:
                row = m.check(site,"X",seq)
                self.assertFalse(row["flags"])
                self.assertAlmostEqual(row["damaged"],.5)
