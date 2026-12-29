from fractions import Fraction as F
import unittest

from .line import classes, paired, frozen_check


class Line(unittest.TestCase):
    def test_invisible(self):
        for b in (F(1,2),F(1)):
            self.assertEqual(classes(b)["remote"],4)
            self.assertEqual(classes(b)["positive"],3)
            self.assertEqual(classes(b)["post"],8)
            self.assertEqual(classes(b)["both"],16)
            self.assertEqual(classes(b)["loop"],8)

    def test_calibration(self):
        for c in (F(0),F(1,2),F(1)):
            self.assertEqual(paired(c)["live"],(1+c*c)/2)
            self.assertEqual(paired(c)["fresh"],F(1,2))

    def test_frozen(self):
        for k in ("1200","1400"):
            self.assertTrue(frozen_check(k))
