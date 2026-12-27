from unittest import TestCase
from fractions import Fraction as F
from . import carrier as c


class TwoSettings(TestCase):
    def test_three(self):
        for key,eta,w in ((43,1,1.155737),(43,F(1,2),1.044294),(18,1,1.064482)):
            row = c.exact(key,F(eta))
            self.assertAlmostEqual(row["W"],w,places=6)
            self.assertGreater(row["linear"],1)
        for key in (43,18,34):
            blank = c.exact(key,F(0))
            self.assertEqual(F(blank["rational"][-1]),0)
            self.assertAlmostEqual(blank["W"],1.,places=12)
        self.assertEqual(F(c.exact(34,F(1))["rational"][-1]),0)
