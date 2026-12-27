from unittest import TestCase
from fractions import Fraction
from . import sectors


class Capacity(TestCase):
    def test_examples(self):
        for x,targets in ((0,[4,4,4,4]),(.1,[None,12,8,4]),(.5,[None,None,8,4]),
                          (.55,[None,None,9,4]),(.6,[None,None,12,4]),(.8,[None,None,None,4])):
            row = sectors.assess(Fraction(str(x)))
            self.assertFalse(row["flags"])
            self.assertEqual(row["totals"],targets)

    def test_square(self):
        row = sectors.covers()
        self.assertEqual(row["minimum"],8)
        self.assertFalse(row["flags"])
