from unittest import TestCase
from fractions import Fraction as F
from . import decision as d


class Horizon(TestCase):
    def test_crossing(self):
        for n in range(1,5):
            full,short = d.values(F(1,100),n)
            self.assertEqual(full==short,n<4)
        self.assertAlmostEqual(float(full),.9048519,places=7)
        self.assertAlmostEqual(float(short),.8958568,places=7)

    def test_controls(self):
        self.assertEqual(d.values(F(1),4),(F(1,2),F(1,2)))
        self.assertEqual(d.values(F(0),1),(F(7,8),F(3,4)))
        self.assertEqual(d.locked(F(1),4,F(1))[0],F(127,128))
