from fractions import Fraction as F
from unittest import TestCase
from . import stability as s


class ZeroGap(TestCase):
    def test_exact_pivot(self):
        k,alpha,beta,random_beta,r = s.audit(4,50,75)
        self.assertEqual(k,4)
        self.assertEqual(alpha,0)
        self.assertEqual(beta,1)
        self.assertEqual(r,F(4,25))
        self.assertEqual(random_beta,1-r*F(81,256))

    def test_touch(self):
        self.assertFalse(s.design(64,7)["possible"])
