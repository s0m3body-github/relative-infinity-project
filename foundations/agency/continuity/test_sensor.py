from fractions import Fraction as F
import unittest

from . import sensor as s


class Sensor(unittest.TestCase):
    def test_blind(self):
        self.assertEqual(s.witness(F(0)),F(1635,2048))
        self.assertEqual(s.witness(F(1,2)),F(46123,65536))

    def test_value_after_latch_plateau(self):
        self.assertIn(F(9,20),s.corners())
        for x in (F(1,4),F(2,5),F(9,20),F(1,2)):
            z = s.reading(x)
            self.assertFalse(z["flags"])
            self.assertEqual(z["own"]>F(46123,65536),x<F(9,20))
            self.assertEqual(z["send"],F(1,2)+F(147,512))
