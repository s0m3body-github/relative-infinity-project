from fractions import Fraction as F
from unittest import TestCase
from .filters import endpoints, mass, check, masks_check


class Filter(TestCase):
    def test_vote(self):
        for d in range(1,9):
            low,high = check(15,8,d,16)
            self.assertEqual(low, F(int(d==8),16**d))
            self.assertLessEqual(high*2, 1)
            self.assertTrue(high>low)

    def test_probabilities(self):
        self.assertEqual(endpoints(3,2,1,4), (0,F(3,8)))
        self.assertEqual(endpoints(3,2,2,4), (F(1,16),F(3,16)))
        self.assertEqual(mass(3,2,2,4,False), [6,9,0,1])
        self.assertEqual(mass(3,2,2,4,True), [7,6,3,0])
        self.assertEqual(masks_check(3,2,2,4,False), 7)

    def test_limits(self):
        # At p=1/2 an expected count 2 exceeds the safe capacity of one.
        self.assertTrue(min(mass(4,2,1,2,False))<0)
        self.assertEqual(endpoints(1,1,1,1), (1,1))
        self.assertEqual(endpoints(6,6,6,12), (F(1,12**6),)*2)
