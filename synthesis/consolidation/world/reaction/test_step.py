"""The leading coefficient fixes the time step before any new pulse."""
from fractions import Fraction as F
import unittest
from . import timing as t


class TimeRule(unittest.TestCase):
    def test_exact_step_and_margin(self):
        for name,value in (("faces",F(2,3)),("middle",F(5,6)),("corners",F(1))):
            self.assertEqual(t.step2(name),value)
            self.assertEqual(t.bound(name)*value<4,name!="corners")

    def test_autocorrelation(self):
        for name in ("faces","middle","corners"):
            for b in (4,8):
                r = t.measure(name,64,b,.5)
                z = t.e.emit(name,64,2,b)
                for k in ("diagonal","off_diagonal"):
                    self.assertAlmostEqual(r[k],z[k],delta=1.e-10)

    def test_forbidden_dispersion_step(self):
        for name in ("faces","middle","corners"):
            with self.assertRaises(ValueError):
                t.measure(name,32,5,float(t.step2(name)*F(9,5))**.5)
