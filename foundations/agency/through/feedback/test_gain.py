"""Predeclared controls on normalization, sign, timing and missing columns."""
import unittest
from .gain import audit, predictions, interval, observations
from cmath import exp, pi


class Tracking(unittest.TestCase):
    def test_zero_effect_at_five(self):
        for h in (.2+.1j, -.4j, 1):
            self.assertEqual(predictions(h,5),[h,h,h,0])

    def test_reclose(self):
        g = .25-.3j
        z = exp(-2j*pi/5)
        h = g/(1+g)
        self.assertAlmostEqual(predictions(h,1)[1],z*g/(1+z*g))

    def test_missing_phase(self):
        for f in range(1,6):
            lo,hi = interval(.65,f)
            for i in range(100):
                value = abs(predictions(.65*exp(.02j*pi*i),f)[1])
                self.assertTrue(lo-1e-12<=value<=hi+1e-12)

    def test_workbook(self):
        rows = observations()
        self.assertEqual(len(rows),30)
        self.assertEqual(rows[0][:2],rows[20][:2])
        self.assertFalse(audit(rows)["cursor_valid"])
        self.assertEqual(rows[0][0],153.82)
