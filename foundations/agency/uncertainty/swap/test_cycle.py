from fractions import Fraction as F
from unittest import TestCase
from . import cycle


class Reuse(TestCase):
    def test_limit(self):
        self.assertEqual(cycle.floor((2,),F(7,25)),F(373,1250))
        self.assertEqual(cycle.floor((1,1,1),F(7,25)),F(1,2))

    def test_small(self):
        self.assertEqual(cycle.risk((2,),F(7,25),1),F(281,625))
        self.assertEqual(cycle.risk((1,1),F(7,25),5),F(1,2))
        self.assertLess(cycle.risk((4,),F(7,25),20),cycle.risk((2,2),F(7,25),20))
