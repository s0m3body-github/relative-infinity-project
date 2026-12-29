"""Check interval inference with a reset baseline independent of the subject."""
from fractions import Fraction as F
import unittest
from .bounds import enclose,diagnostic,passes


class Bounds(unittest.TestCase):
    def test_blind(self):
        for v in (F(1,2),F(1,8),F(0)):
            # Excluding random error exposes the unidentifiable boundary v=0.
            obs = (F(1,2),F(1,2)-v/2,F(1,2)-v/4)
            self.assertEqual(enclose(obs,F(0)),(F(1,2)-v,F(1,2)-v) if v else (0,F(1,2)))

    def test_rate(self):
        self.assertEqual(diagnostic("stored",F(1,2)),(F(1,2),F(1,4),F(3,8)))
        self.assertFalse(passes(F(0),16,False))
        self.assertTrue(passes(F(1),15,False))
        self.assertTrue(passes(F(1,2),15,True))
