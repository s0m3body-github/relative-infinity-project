from fractions import Fraction as F
from unittest import TestCase
from . import late


class Late(TestCase):
    def test_in_flight(self):
        for x in (0,1):
            t = (1,0,1,0)
            raw,record = late.route(t,x)
            self.assertEqual(raw,t if not x else (1,0,0,1))
            self.assertEqual(record,x)
            self.assertEqual(late.read(raw,record),1)
            self.assertEqual(late.read(raw,1-record),-1)
            self.assertEqual(late.read(raw,None),0)
            self.assertEqual(late.route(t,x,"isolated"),(t,x))
            self.assertEqual(late.route(t,x,"leak"),(raw,record))

    def test_counts(self):
        self.assertEqual(late.cdf(3,F(1,2),1),F(1,2))
        self.assertEqual(late.cdf(3,F(2,3),0),F(1,27))
        self.assertEqual(late.cdf(0,F(1,3),-1),0)
        self.assertEqual(late.cdf(0,F(1,3),0),1)

    def test_no_promised_support(self):
        self.assertIsNone(late.cap(F(1,2),F(1,2),F(1,4)))
        self.assertIsNone(late.cap(F(1,2),F(2,3),0))
