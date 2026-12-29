from fractions import Fraction as F
import unittest

from .line import HALF
from .ties import band, effects, envelope


class Robust(unittest.TestCase):
    def test_two_units(self):
        for p in (F(1, 4), HALF, F(3, 4)):
            v, lo, hi = band((2, 8), (8, 8), 1, p, True, True)
            self.assertEqual(v, max(p, HALF))
            self.assertEqual((lo, hi), (HALF*int(p < HALF), HALF*int(p <= HALF)))

    def test_burn_last(self):
        for copy in (False, True):
            for p in (F(1, 4), F(1, 3), F(2, 5), F(3, 4), F(1)):
                v = effects((3, 4), (8, 8), 1, p, copy, True)
                self.assertEqual(v["tested"][0], max(HALF, (1+3*p)/4))
                self.assertEqual(v["buy"], F(1, 3) < p < 1)
                if F(1, 3) < p < HALF:
                    self.assertEqual(v["change"], "loss")

    def test_nondepleting(self):
        for p, direction in ((F(1, 8), "loss"), (HALF, "gain")):
            z = effects((5, 4), (8, 8), 3, p, True, False)
            self.assertTrue(z["buy"])
            self.assertEqual(z["change"], direction)
        self.assertTrue(envelope((5, 4), (8, 8), 3, True, False))
