from fractions import Fraction as F
import unittest

from . import offer


class Entry(unittest.TestCase):
    def test_deadlines(self):
        check = offer.clock()
        self.assertEqual(check["flags"],[])
        self.assertEqual(check["prefix"][-1],"72457/32768")

    def test_release(self):
        for b in (F(0),F(83,196),F(48,49),F(1)):
            scores = offer.options(14,F(7,8),b,F(3,4),F(1))
            self.assertEqual(scores["skip_send"],F(7,16))
            self.assertEqual(scores["own"],F(339,1024))
            self.assertEqual(scores["send"],(1+b*F(49,64))/4)
            self.assertEqual(scores["send"]>scores["skip_send"],b>F(48,49))

    def test_receiver_can_fail(self):
        scores=offer.options(14,F(7,8),F(1),F(1),F(1,2))
        self.assertEqual(scores["own"],max(scores.values()))
