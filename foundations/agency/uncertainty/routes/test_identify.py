from fractions import Fraction as F
from unittest import TestCase
from . import identify as a


class Naming(TestCase):
    def test_exact(self):
        self.assertEqual(a.curve(1,1),[F(1,2),1])
        self.assertEqual(a.curve(2,2),[F(1,4),F(1,2),F(5,8)])
        self.assertEqual(a.optimum((2,1),1),5)
        for m in (1,2,3,4):
            for t,p in enumerate(a.curve(m,10)):
                self.assertEqual(a.optimum((0,)*m,t)/(2*m),p)

    def test_still_unnamed(self):
        reader = a.Name(4,3,1)
        self.assertEqual(reader.report(),(3,1))
        reader.hear(0)
        self.assertEqual(reader.report(),(3,0))
        reader.hear(1)
        self.assertEqual(reader.report(),(0,1))
