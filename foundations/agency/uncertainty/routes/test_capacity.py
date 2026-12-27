from fractions import Fraction as F
from unittest import TestCase
from . import capacity as p


class Resource(TestCase):
    def test_limit(self):
        self.assertEqual(p.risk(1,0,300),1)
        self.assertEqual(p.risk(1,10,5),F(1,16))
        self.assertEqual(p.risk(2,3,200),F(1,2))
        self.assertEqual(p.risk(3,5,7),F(11,16))

    def test_splits(self):
        self.assertEqual(p.envelope(3,0),1)
        self.assertEqual(p.envelope(8,1),4)
        self.assertEqual(p.envelope(5,1),F(13,4))
