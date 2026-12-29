from fractions import Fraction as F
from unittest import TestCase
from .optics import certificates, measure


class Score(TestCase):
    def test_chance_can_mask_perfect_participation(self):
        lo,hi = certificates(F(1,2))
        self.assertEqual(measure(lo), (F(1,2),F(1,2),0))
        self.assertEqual(measure(hi), (F(1,2),F(1,2),1))

    def test_sign_is_irrelevant(self):
        for i in range(41):
            p = F(i,40)
            lo,hi = certificates(p)
            self.assertEqual(measure(lo), (p,p,abs(2*p-1)))
            self.assertEqual(measure(hi), (p,p,1))
